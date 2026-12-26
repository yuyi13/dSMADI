"""
Script: pipeline.py
Objective: Run all steps from the tower archives to the result tables.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-05
Last updated: 2026-12-25
Inputs: YAML settings, FLUXNET archives, and optionally OzFlux files and the extracted (d)SMADI series.
Outputs: Daily, rolling and audit tables, and matched and correlation tables with (d)SMADI (CSV).
Usage: Import run_pipeline from step2.1_calculate_tower_esi.py.
Dependencies: numpy, pandas, pyyaml
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml

from flux_esi.aggregate import aggregate_daily, aggregate_windows
from flux_esi.archives import discover_fluxnet_archives, discover_ozflux_l3, fluxnet_sites
from flux_esi.io_fluxnet import read_fluxnet_site
from flux_esi.matching import (
    join_dsmadi,
    load_ci_extracts,
    load_dsmadi_extracts,
    summarize_correlations,
)
from flux_esi.standardize import add_standardized_anomalies


# Folder of the workflow, the start of relative paths in the settings.
WORKFLOW_ROOT = Path(__file__).resolve().parents[2]
PATH_SETTINGS = (
    (None, "archive_root"),
    (None, "output_dir"),
    ("ozflux", "l3_dir"),
    ("ozflux", "sites_csv"),
    ("dsmadi", "extracted_dir"),
    ("dsmadi", "ci_dir"),
)


def load_config(path: str | Path) -> dict[str, Any]:
    """Load the YAML settings and make their paths independent of the working folder."""
    with Path(path).open(encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError(f"Invalid configuration: {path}")
    for section, name in PATH_SETTINGS:
        entries = config if section is None else config.get(section)
        if entries and name in entries:
            entries[name] = str(WORKFLOW_ROOT / Path(entries[name]).expanduser())
    return config


def _filter_ozflux_sites(sites: pd.DataFrame, selected: set[str] | None) -> pd.DataFrame:
    if selected is None:
        return sites
    mask = sites["sitename"].isin(selected) | sites["siteid"].isin(selected)
    return sites.loc[mask].reset_index(drop=True)


def _write_csv(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False)


def _site_audit_from_daily(daily: pd.DataFrame) -> pd.DataFrame:
    if daily.empty:
        return pd.DataFrame()
    records: list[dict] = []
    group_columns = [column for column in ("source", "site_id", "site_name") if column in daily.columns]
    for keys, group in daily.groupby(group_columns, dropna=False):
        key_values = keys if isinstance(keys, tuple) else (keys,)
        base = dict(zip(group_columns, key_values, strict=True))
        records.append(
            {
                **base,
                "first_date": group["date"].min(),
                "last_date": group["date"].max(),
                "n_days": int(len(group)),
                "n_aet_days": int(group["aet_mm"].notna().sum()),
                "n_pet_days": int(group["pet_mm"].notna().sum()),
                "n_esi_days": int(group["esi_raw"].notna().sum()),
                "n_esi_ebc_days": int(group["esi_raw_ebc"].notna().sum()),
                "median_aet_valid_fraction": float(group["aet_valid_fraction"].median(skipna=True)),
                "median_pet_valid_fraction": float(group["pet_valid_fraction"].median(skipna=True)),
            }
        )
    return pd.DataFrame.from_records(records)


def _process_ozflux(config: dict[str, Any], selected_sites: set[str] | None) -> tuple[list[pd.DataFrame], list[dict]]:
    # Only OzFlux files need xarray and netCDF4.
    from flux_esi.io_ozflux import read_ozflux_site

    frames: list[pd.DataFrame] = []
    audit: list[dict] = []
    oz_config = config.get("ozflux")
    if not oz_config:
        raise ValueError("Enter the section ozflux in config/settings.yaml to read OzFlux files.")
    sites = pd.read_csv(oz_config["sites_csv"])
    sites = _filter_ozflux_sites(sites, selected_sites)
    discovered = discover_ozflux_l3(
        oz_config["l3_dir"],
        sites,
        include_deprecated=bool(oz_config.get("include_deprecated", False)),
    )
    for _, site in sites.iterrows():
        site_name = str(site["sitename"])
        paths = discovered.get(site_name, [])
        if not paths:
            audit.append({"source": "ozflux_l3", "site_name": site_name, "status": "missing_archive"})
            continue
        frame = read_ozflux_site(paths, site)
        frames.append(frame)
        audit.append(
            {
                "source": "ozflux_l3",
                "site_name": site_name,
                "site_id": str(site.get("siteid", site_name)),
                "status": "read",
                "n_files": len(paths),
                "n_records": len(frame),
                "first_timestamp": frame["timestamp"].min() if not frame.empty else pd.NaT,
                "last_timestamp": frame["timestamp"].max() if not frame.empty else pd.NaT,
            }
        )
    return frames, audit


def _process_fluxnet(config: dict[str, Any], selected_sites: set[str] | None) -> tuple[list[pd.DataFrame], list[dict]]:
    frames: list[pd.DataFrame] = []
    audit: list[dict] = []
    archive_root = Path(config["archive_root"])
    archives = discover_fluxnet_archives(archive_root)
    site_ids = sorted(archives if selected_sites is None else selected_sites)
    for _, site in fluxnet_sites(archive_root, site_ids).iterrows():
        site_id = str(site["site_id"])
        path = archives.get(site_id)
        if path is None:
            audit.append({"source": "fluxnet", "site_id": site_id, "status": "missing_archive"})
            continue
        frame = read_fluxnet_site(path, site)
        frames.append(frame)
        audit.append(
            {
                "source": "fluxnet",
                "site_name": str(site["site_name"]),
                "site_id": site_id,
                "status": "read",
                "n_files": 1,
                "n_records": len(frame),
                "first_timestamp": frame["timestamp"].min() if not frame.empty else pd.NaT,
                "last_timestamp": frame["timestamp"].max() if not frame.empty else pd.NaT,
            }
        )
    return frames, audit


def run_pipeline(
    config_path: str | Path,
    network: str = "fluxnet",
    selected_site_values: list[str] | None = None,
    archive_root: str | Path | None = None,
    output_dir: str | Path | None = None,
) -> dict[str, Path]:
    """Calculate AET, PET, and ESI at the towers and return the paths of the tables."""
    config = load_config(config_path)
    if archive_root is not None:
        config["archive_root"] = str(archive_root)
    selected_sites = set(selected_site_values) if selected_site_values else None
    networks = {"ozflux", "fluxnet"} if network == "all" else {network}
    out_dir = Path(output_dir or config["output_dir"])

    subdaily_frames: list[pd.DataFrame] = []
    read_audit: list[dict] = []
    if "ozflux" in networks:
        frames, audit = _process_ozflux(config, selected_sites)
        subdaily_frames.extend(frames)
        read_audit.extend(audit)
    if "fluxnet" in networks:
        frames, audit = _process_fluxnet(config, selected_sites)
        subdaily_frames.extend(frames)
        read_audit.extend(audit)

    read_sites = {
        str(row[name])
        for row in read_audit
        if row["status"] == "read"
        for name in ("site_id", "site_name")
    }
    if not read_sites or (selected_sites and not selected_sites <= read_sites):
        missing = ", ".join(sorted((selected_sites or set()) - read_sites)) or "any tower"
        raise FileNotFoundError(
            f"No archive of {missing}. Step 1.1 downloads FLUXNET archives to "
            f"{config['archive_root']}."
        )
    out_dir.mkdir(parents=True, exist_ok=True)

    subdaily = pd.concat(subdaily_frames, ignore_index=True)
    daily = aggregate_daily(
        subdaily,
        min_valid_fraction=float(config["quality"]["min_daily_valid_fraction"]),
    )
    windows = aggregate_windows(
        daily,
        window_days=tuple(int(value) for value in config["windows"]["days"]),
        min_valid_fraction=float(config["quality"]["min_window_valid_fraction"]),
    )
    windows = add_standardized_anomalies(
        windows,
        min_years=int(config["standardization"]["min_years"]),
        doy_window_days=int(config["standardization"]["doy_window_days"]),
    )

    matched = pd.DataFrame()
    correlations = pd.DataFrame()
    compare = bool(config.get("dsmadi")) and "ozflux" in networks
    if compare:
        ozflux_window = windows.loc[windows["source"] == "ozflux_l3"].copy()
        site_names = sorted(ozflux_window["site_name"].dropna().unique().tolist())
        dsmadi_tables = load_dsmadi_extracts(config["dsmadi"]["extracted_dir"], site_names)
        ci_tables = load_ci_extracts(
            config["dsmadi"]["ci_dir"],
            site_names,
            lag_days=int(config["dsmadi"].get("ci_lag_days", 14)),
        )
        for site_name, ci_table in ci_tables.items():
            if site_name in dsmadi_tables:
                dsmadi_tables[site_name] = dsmadi_tables[site_name].merge(
                    ci_table[["time_utc", "smadi_ci_in_situ"]],
                    on="time_utc",
                    how="left",
                )
        matched = join_dsmadi(ozflux_window, dsmadi_tables)
        correlations = summarize_correlations(
            matched,
            min_pairs=int(config["dsmadi"].get("min_correlation_pairs", 20)),
        )

    tables = {
        "daily": (daily, "tower_daily_flux_esi.csv"),
        "windows": (windows, "tower_window_flux_esi.csv"),
        "site_audit": (_site_audit_from_daily(daily), "site_audit.csv"),
        "read_audit": (pd.DataFrame.from_records(read_audit), "archive_read_audit.csv"),
    }
    if compare:
        tables["matched"] = (matched, "tower_dsmadi_match.csv")
        tables["correlations"] = (correlations, "tower_dsmadi_correlations.csv")
    paths = {}
    for name, (frame, file_name) in tables.items():
        paths[name] = out_dir / file_name
        _write_csv(frame, paths[name])
    return paths


def summarize_outputs(paths: dict[str, Path]) -> pd.DataFrame:
    """Return a compact file-size and row-count summary for generated CSVs."""
    records: list[dict] = []
    for name, path in paths.items():
        row_count = 0
        if path.exists() and path.stat().st_size > 0:
            try:
                row_count = int(sum(1 for _ in path.open(encoding="utf-8")) - 1)
            except OSError:
                row_count = np.nan
        records.append({"output": name, "path": str(path), "rows": row_count, "bytes": path.stat().st_size if path.exists() else 0})
    return pd.DataFrame.from_records(records)
