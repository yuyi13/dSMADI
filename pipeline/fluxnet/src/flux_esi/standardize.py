"""
Script: standardize.py
Objective: Add standardised anomalies of ESI relative to the climatology of the day of year.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Windowed tables with date and site columns.
Outputs: The same tables with z-scores and the sample size of each climatology.
Usage: Import add_standardized_anomalies.
Dependencies: numpy, pandas
"""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np
import pandas as pd


def _circular_doy_distance(a: pd.Series, b: int) -> pd.Series:
    distance = (a - b).abs()
    return pd.concat([distance, 366 - distance], axis=1).min(axis=1)


def _group_columns(frame: pd.DataFrame) -> list[str]:
    return [column for column in ("source", "site_id", "window_days") if column in frame.columns]


def add_standardized_anomalies(
    frame: pd.DataFrame,
    value_columns: Iterable[str] = ("esi_raw", "esi_raw_ebc"),
    min_years: int = 5,
    doy_window_days: int = 31,
) -> pd.DataFrame:
    """Add DOY-window z-scores for ESI-like tower stress metrics."""
    if frame.empty:
        return frame.copy()

    result = frame.copy()
    result["date"] = pd.to_datetime(result["date"])
    result["_doy"] = result["date"].dt.dayofyear
    result["_year"] = result["date"].dt.year
    half_window = int(doy_window_days // 2)

    group_columns = _group_columns(result)
    for value_column in value_columns:
        z_column = value_column.replace("raw", "z")
        n_column = f"clim_n_{value_column}"
        result[z_column] = np.nan
        result[n_column] = 0

        for _, group in result.groupby(group_columns, dropna=False):
            valid_group = group.loc[group[value_column].notna(), ["_doy", "_year", value_column]]
            if valid_group.empty:
                continue
            for doy in range(1, 367):
                candidates = valid_group.loc[
                    _circular_doy_distance(valid_group["_doy"], doy) <= half_window
                ]
                if candidates["_year"].nunique() < min_years:
                    continue
                std = float(candidates[value_column].std(ddof=1))
                if not np.isfinite(std) or std <= 0.0:
                    continue
                mean = float(candidates[value_column].mean())
                target_index = group.index[group["_doy"] == doy]
                result.loc[target_index, z_column] = (
                    result.loc[target_index, value_column] - mean
                ) / std
                result.loc[target_index, n_column] = int(candidates[value_column].notna().sum())

    return result.drop(columns=["_doy", "_year"])
