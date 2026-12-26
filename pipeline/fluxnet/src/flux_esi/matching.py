"""
Script: matching.py
Objective: Join tower ESI with the SMADI and dSMADI series extracted at the towers.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Windowed tower tables and the extracted series and condition indices of each site.
Outputs: Matched tables and correlations by site and window.
Usage: Import from flux_esi.pipeline.
Dependencies: numpy, pandas
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


def compute_ci_smadi(ci_frame: pd.DataFrame, lag_days: int = 14) -> pd.Series:
    """Compute in-situ SMADI from component CI files using the existing forward VCI lag."""
    vci_lag = pd.to_numeric(ci_frame["vci_ub"], errors="coerce").shift(-lag_days)
    values = (
        pd.to_numeric(ci_frame["rsmci"], errors="coerce")
        * pd.to_numeric(ci_frame["rtci"], errors="coerce")
        / vci_lag
    )
    values = values.where(np.isfinite(values))
    return values.clip(lower=0.0, upper=5.0)


def load_dsmadi_extracts(directory: str | Path, site_names: list[str]) -> dict[str, pd.DataFrame]:
    """Load existing per-site extracted dSMADI CSV files."""
    base = Path(directory)
    tables: dict[str, pd.DataFrame] = {}
    for site_name in site_names:
        path = base / f"{site_name}_extracted_data.csv"
        if path.exists():
            tables[site_name] = pd.read_csv(path)
    return tables


def load_ci_extracts(directory: str | Path, site_names: list[str], lag_days: int = 14) -> dict[str, pd.DataFrame]:
    """Load component CI CSVs and append an in-situ SMADI diagnostic column."""
    base = Path(directory)
    tables: dict[str, pd.DataFrame] = {}
    for site_name in site_names:
        path = base / f"{site_name}_ci_in_situ.csv"
        if path.exists():
            frame = pd.read_csv(path)
            frame["smadi_ci_in_situ"] = compute_ci_smadi(frame, lag_days=lag_days)
            tables[site_name] = frame
    return tables


def _prepare_site_table(site_name: str, table: pd.DataFrame) -> pd.DataFrame:
    out = table.copy()
    out["site_name"] = site_name
    out["date"] = pd.to_datetime(out["time_utc"]).dt.floor("D")
    keep = [
        column for column in (
            "site_name",
            "date",
            "smadi_5km",
            "smadi_100m",
            "smadi_ci_in_situ",
            "rsmci",
            "rtci",
            "vci",
            "vci_ub",
        )
        if column in out.columns
    ]
    return out[keep]


def join_dsmadi(tower: pd.DataFrame, dsmadi_tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Inner-join tower stress metrics to extracted dSMADI tables by site and date."""
    if tower.empty or not dsmadi_tables:
        return pd.DataFrame()
    prepared = [_prepare_site_table(site_name, table) for site_name, table in dsmadi_tables.items()]
    dsmadi = pd.concat(prepared, ignore_index=True)
    tower_copy = tower.copy()
    tower_copy["date"] = pd.to_datetime(tower_copy["date"]).dt.floor("D")
    return tower_copy.merge(dsmadi, on=["site_name", "date"], how="inner")


def summarize_correlations(
    matched: pd.DataFrame,
    tower_columns: tuple[str, ...] = ("esi_raw", "esi_z", "esi_raw_ebc", "esi_z_ebc"),
    smadi_columns: tuple[str, ...] = ("smadi_5km", "smadi_100m", "smadi_ci_in_situ"),
    min_pairs: int = 20,
) -> pd.DataFrame:
    """Summarize Pearson and Spearman correlations by site, window, and metric pair."""
    if matched.empty:
        return pd.DataFrame()
    records: list[dict] = []
    group_columns = [
        column for column in ("source", "site_id", "site_name", "window_days") if column in matched.columns
    ]
    for keys, group in matched.groupby(group_columns, dropna=False):
        key_values = keys if isinstance(keys, tuple) else (keys,)
        base = dict(zip(group_columns, key_values, strict=True))
        for tower_column in tower_columns:
            if tower_column not in group.columns:
                continue
            for smadi_column in smadi_columns:
                if smadi_column not in group.columns:
                    continue
                pair = group[[tower_column, smadi_column]].replace([np.inf, -np.inf], np.nan).dropna()
                if len(pair) < min_pairs:
                    continue
                records.append(
                    {
                        **base,
                        "tower_metric": tower_column,
                        "smadi_metric": smadi_column,
                        "n_pairs": int(len(pair)),
                        "pearson_r": float(pair[tower_column].corr(pair[smadi_column], method="pearson")),
                        "spearman_r": float(pair[tower_column].corr(pair[smadi_column], method="spearman")),
                    }
                )
    return pd.DataFrame.from_records(records)
