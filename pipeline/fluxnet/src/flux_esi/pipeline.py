"""
Script: pipeline.py
Objective: Orchestrate tower ET/PET processing for OzFlux and scratch FLUXNET archives.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Workflow YAML, OzFlux L3 archive, FLUXNET zips, and existing dSMADI extracts.
Outputs: Daily, rolling-window, matched, correlation, and audit CSV files.
Usage: Import run_pipeline from scripts/run_flux_esi_pipeline.py.
Dependencies: numpy, pandas, pyyaml
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml

from flux_esi.aggregate import aggregate_daily, aggregate_windows
from flux_esi.archives import discover_fluxnet_zips, discover_ozflux_l3
from flux_esi.io_fluxnet import read_fluxnet_site
from flux_esi.io_ozflux import read_ozflux_site
from flux_esi.matching import (
    join_dsmadi,
    load_ci_extracts,
    load_dsmadi_extracts,
    summarize_correlations,
)
from flux_esi.standardize import add_standardized_anomalies


def load_config(path: str | Path) -> dict[str, Any]:
    """Load a non-empty YAML configuration file."""
    with Path(path).open(encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError(f"Invalid configuration: {path}")
    return config


def _split_sites(values: list[str] | None) -> set[str] | None:
    if not values:
        return None
    selected: set[str] = set()
    for value in values:
        selected.update(part.strip() for part in value.split(",") if part.strip())
    return selected


def _filter_ozflux_sites(sites: pd.DataFrame, selected: set[str] | None) -> pd.DataFrame:
    if selected is None:
        return sites
    mask = sites["sitename"].isin(selected) | sites["siteid"].isin(selected)
    return sites.loc[mask].reset_index(drop=True)


def _filter_fluxnet_sites(sites: pd.DataFrame, selected: set[str] | None) -> pd.DataFrame:
    if selected is None:
        return sites
    mask = sites["site_id"].isin(selected) | sites["site_name"].isin(selected)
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
    frames: list[pd.DataFrame] = []
    audit: list[dict] = []
    oz_config = config["ozflux"]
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
    flux_config = config["fluxnet"]
    sites = pd.read_csv(flux_config["sites_csv"])
    sites = _filter_fluxnet_sites(sites, selected_sites)
    discovered = discover_fluxnet_zips(flux_config["zip_dir"], sites)
    for _, site in sites.iterrows():
        site_id = str(site["site_id"])
        path = discovered.get(site_id)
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
    sources: str = "all",
    selected_site_values: list[str] | None = None,
    output_dir: str | Path | None = None,
) -> dict[str, Path]:
    """Run the local tower ET/PET workflow and return output paths."""
    config = load_config(config_path)
    selected_sites = _split_sites(selected_site_values)
    run_sources = {"ozflux", "fluxnet"} if sources == "all" else {sources}
    out_dir = Path(output_dir or config["output_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)

    subdaily_frames: list[pd.DataFrame] = []
    read_audit: list[dict] = []
    if "ozflux" in run_sources:
        frames, audit = _process_ozflux(config, selected_sites)
        subdaily_frames.extend(frames)
        read_audit.extend(audit)
    if "fluxnet" in run_sources:
        frames, audit = _process_fluxnet(config, selected_sites)
        subdaily_frames.extend(frames)
        read_audit.extend(audit)

    if not subdaily_frames:
        raise RuntimeError("No tower input archives were read.")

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
    if "dsmadi" in config and "ozflux" in run_sources:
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

    daily_path = out_dir / "tower_daily_flux_esi.csv"
    window_path = out_dir / "tower_window_flux_esi.csv"
    matched_path = out_dir / "tower_dsmadi_match.csv"
    correlation_path = out_dir / "tower_dsmadi_correlations.csv"
    audit_path = out_dir / "site_audit.csv"
    read_audit_path = out_dir / "archive_read_audit.csv"

    site_audit = _site_audit_from_daily(daily)
    _write_csv(daily, daily_path)
    _write_csv(windows, window_path)
    _write_csv(matched, matched_path)
    _write_csv(correlations, correlation_path)
    _write_csv(site_audit, audit_path)
    _write_csv(pd.DataFrame.from_records(read_audit), read_audit_path)

    return {
        "daily": daily_path,
        "windows": window_path,
        "matched": matched_path,
        "correlations": correlation_path,
        "site_audit": audit_path,
        "read_audit": read_audit_path,
    }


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
