"""
Script: aggregate.py
Objective: Aggregate sub-daily tower records to daily and rolling actual ET (AET), PET and their ratio.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Half-hourly or hourly tower records in the common format of the reader modules.
Outputs: Daily and rolling AET, PET, AET/PET, evaporative fraction and energy-balance-corrected variants.
Usage: Import aggregate_daily and aggregate_windows.
Dependencies: numpy, pandas
"""

from __future__ import annotations

from collections.abc import Iterable
import math

import numpy as np
import pandas as pd

from flux_esi.physics import (
    fao56_penman_monteith_pet_mm_day,
    le_to_et_mm,
    net_radiation_mj_m2_day,
)


REQUIRED_PET_COLUMNS = ("rn_w_m2", "g_w_m2", "ta_c", "vpd_kpa", "pressure_kpa", "wind_m_s")
METADATA_COLUMNS = ("source", "site_id", "site_name", "lat", "lon")


def infer_timestep_seconds(timestamps: pd.Series) -> float:
    """Infer the dominant timestep from ordered timestamps."""
    ordered = pd.to_datetime(timestamps).sort_values()
    diffs = ordered.diff().dropna().dt.total_seconds()
    diffs = diffs[(diffs > 0.0) & (diffs <= 4.0 * 3600.0)]
    if diffs.empty:
        raise ValueError("Cannot infer timestep from fewer than two ordered timestamps.")
    return float(diffs.median())


def _finite_all(frame: pd.DataFrame, columns: Iterable[str]) -> pd.Series:
    existing = [column for column in columns if column in frame.columns]
    if len(existing) != len(tuple(columns)):
        return pd.Series(False, index=frame.index)
    return frame[existing].replace([np.inf, -np.inf], np.nan).notna().all(axis=1)


def _first_value(frame: pd.DataFrame, column: str) -> object:
    if column not in frame.columns:
        return None
    values = frame[column].dropna()
    if values.empty:
        return None
    return values.iloc[0]


def _physical_filter(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    ranges = {
        "le_w_m2": (-500.0, 1000.0),
        "le_corr_w_m2": (-500.0, 1500.0),
        "h_w_m2": (-500.0, 1200.0),
        "rn_w_m2": (-300.0, 1400.0),
        "g_w_m2": (-500.0, 500.0),
        "ta_c": (-50.0, 65.0),
        "vpd_kpa": (0.0, 12.0),
        "pressure_kpa": (60.0, 110.0),
        "wind_m_s": (0.0, 80.0),
    }
    for column, (lower, upper) in ranges.items():
        if column in out.columns:
            values = pd.to_numeric(out[column], errors="coerce")
            out[column] = values.where((values >= lower) & (values <= upper))
    return out


def aggregate_daily(frame: pd.DataFrame, min_valid_fraction: float = 0.8) -> pd.DataFrame:
    """Aggregate standardized sub-daily flux records to daily ET/PET metrics."""
    if frame.empty:
        return pd.DataFrame()
    if "timestamp" not in frame.columns or "site_id" not in frame.columns:
        raise ValueError("Input frame must contain timestamp and site_id columns.")

    data = _physical_filter(frame)
    data["timestamp"] = pd.to_datetime(data["timestamp"])
    data = data.sort_values(["site_id", "timestamp"])
    records: list[dict] = []

    for site_id, site_frame in data.groupby("site_id", dropna=False):
        timestep_seconds = infer_timestep_seconds(site_frame["timestamp"])
        expected_per_day = max(1, int(round(86_400.0 / timestep_seconds)))
        site_frame = site_frame.copy()
        site_frame["date"] = site_frame["timestamp"].dt.floor("D")

        for date_value, day in site_frame.groupby("date", sort=True):
            record = {
                "date": pd.Timestamp(date_value),
                "site_id": site_id,
                "n_expected": expected_per_day,
                "n_records": int(len(day)),
                "timestep_seconds": timestep_seconds,
            }
            for column in METADATA_COLUMNS:
                record[column] = _first_value(day, column)
            record["site_id"] = site_id

            aet_valid = _finite_all(day, ("le_w_m2", "ta_c"))
            aet_valid_fraction = float(aet_valid.sum()) / expected_per_day
            record["aet_valid_fraction"] = min(aet_valid_fraction, 1.0)
            if aet_valid_fraction >= min_valid_fraction:
                et_steps = le_to_et_mm(
                    day.loc[aet_valid, "le_w_m2"].to_numpy(),
                    day.loc[aet_valid, "ta_c"].to_numpy(),
                    timestep_seconds,
                )
                aet_unclipped = float(np.nansum(et_steps))
                record["aet_mm_unclipped"] = aet_unclipped
                record["aet_mm"] = max(aet_unclipped, 0.0)
            else:
                record["aet_mm_unclipped"] = np.nan
                record["aet_mm"] = np.nan

            pet_valid = _finite_all(day, REQUIRED_PET_COLUMNS)
            pet_valid_fraction = float(pet_valid.sum()) / expected_per_day
            record["pet_valid_fraction"] = min(pet_valid_fraction, 1.0)
            if pet_valid_fraction >= min_valid_fraction:
                pet_day = day.loc[pet_valid, list(REQUIRED_PET_COLUMNS)]
                rn_mj = net_radiation_mj_m2_day(pet_day["rn_w_m2"].mean())
                g_mj = net_radiation_mj_m2_day(pet_day["g_w_m2"].mean())
                record["rn_mj_m2_day"] = float(rn_mj)
                record["g_mj_m2_day"] = float(g_mj)
                record["ta_c_mean"] = float(pet_day["ta_c"].mean())
                record["vpd_kpa_mean"] = float(pet_day["vpd_kpa"].mean())
                record["pressure_kpa_mean"] = float(pet_day["pressure_kpa"].mean())
                record["wind2_m_s_mean"] = float(pet_day["wind_m_s"].mean())
                record["pet_mm"] = float(
                    fao56_penman_monteith_pet_mm_day(
                        rn_mj_m2_day=record["rn_mj_m2_day"],
                        g_mj_m2_day=record["g_mj_m2_day"],
                        ta_c=record["ta_c_mean"],
                        wind2_m_s=record["wind2_m_s_mean"],
                        vpd_kpa=record["vpd_kpa_mean"],
                        pressure_kpa=record["pressure_kpa_mean"],
                    )
                )
            else:
                for column in (
                    "rn_mj_m2_day",
                    "g_mj_m2_day",
                    "ta_c_mean",
                    "vpd_kpa_mean",
                    "pressure_kpa_mean",
                    "wind2_m_s_mean",
                    "pet_mm",
                ):
                    record[column] = np.nan

            ebc_valid = _finite_all(day, ("le_corr_w_m2", "ta_c"))
            if ebc_valid.sum() / expected_per_day >= min_valid_fraction:
                et_corr_steps = le_to_et_mm(
                    day.loc[ebc_valid, "le_corr_w_m2"].to_numpy(),
                    day.loc[ebc_valid, "ta_c"].to_numpy(),
                    timestep_seconds,
                )
                record["aet_mm_ebc"] = max(float(np.nansum(et_corr_steps)), 0.0)
                record["ebc_method"] = "product_corrected_le"
            elif aet_valid_fraction >= min_valid_fraction:
                energy_valid = _finite_all(day, ("le_w_m2", "h_w_m2", "rn_w_m2", "g_w_m2"))
                if energy_valid.sum() / expected_per_day >= min_valid_fraction:
                    le_energy = float(np.nansum(day.loc[energy_valid, "le_w_m2"]))
                    h_energy = float(np.nansum(day.loc[energy_valid, "h_w_m2"]))
                    available = float(
                        np.nansum(day.loc[energy_valid, "rn_w_m2"] - day.loc[energy_valid, "g_w_m2"])
                    )
                    turbulent = le_energy + h_energy
                    if math.isfinite(turbulent) and abs(turbulent) > 1.0 and available > 0.0:
                        factor = available / turbulent
                        record["aet_mm_ebc"] = max(record["aet_mm"] * factor, 0.0)
                        record["ebc_method"] = "daily_bowen_ratio"
                    else:
                        record["aet_mm_ebc"] = np.nan
                        record["ebc_method"] = "not_available"
                else:
                    record["aet_mm_ebc"] = np.nan
                    record["ebc_method"] = "not_available"
            else:
                record["aet_mm_ebc"] = np.nan
                record["ebc_method"] = "not_available"

            ef_valid = _finite_all(day, ("le_w_m2", "h_w_m2"))
            record["ef_valid_fraction"] = min(float(ef_valid.sum()) / expected_per_day, 1.0)
            if record["ef_valid_fraction"] >= min_valid_fraction:
                le_sum = float(np.nansum(day.loc[ef_valid, "le_w_m2"]))
                h_sum = float(np.nansum(day.loc[ef_valid, "h_w_m2"]))
                denominator = le_sum + h_sum
                ef = le_sum / denominator if denominator > 0.0 else np.nan
                record["evaporative_fraction"] = ef if np.isfinite(ef) and 0.0 <= ef <= 1.0 else np.nan
            else:
                record["evaporative_fraction"] = np.nan

            if np.isfinite(record["aet_mm"]) and np.isfinite(record["pet_mm"]) and record["pet_mm"] > 0.0:
                record["esi_raw"] = record["aet_mm"] / record["pet_mm"]
            else:
                record["esi_raw"] = np.nan
            if np.isfinite(record["aet_mm_ebc"]) and np.isfinite(record["pet_mm"]) and record["pet_mm"] > 0.0:
                record["esi_raw_ebc"] = record["aet_mm_ebc"] / record["pet_mm"]
            else:
                record["esi_raw_ebc"] = np.nan

            records.append(record)

    return pd.DataFrame.from_records(records).sort_values(["site_id", "date"]).reset_index(drop=True)


def _group_columns(frame: pd.DataFrame) -> list[str]:
    columns = [column for column in ("source", "site_id", "site_name") if column in frame.columns]
    return columns or ["site_id"]


def aggregate_windows(
    daily: pd.DataFrame,
    window_days: Iterable[int] = (1, 7, 14, 30),
    min_valid_fraction: float = 0.8,
) -> pd.DataFrame:
    """Aggregate daily AET and PET to trailing windows using ratios of sums."""
    if daily.empty:
        return pd.DataFrame()

    records: list[pd.DataFrame] = []
    group_columns = _group_columns(daily)
    metadata_columns = [
        column for column in ("source", "site_id", "site_name", "lat", "lon") if column in daily.columns
    ]

    for _, group in daily.groupby(group_columns, dropna=False):
        group = group.sort_values("date").copy()
        date_index = pd.date_range(group["date"].min(), group["date"].max(), freq="D")
        indexed = group.set_index("date").reindex(date_index)
        indexed.index.name = "date"
        for column in metadata_columns:
            if column in group.columns:
                indexed[column] = indexed[column].ffill().bfill()

        for window in window_days:
            min_periods = max(1, int(math.ceil(window * min_valid_fraction)))
            raw_valid = indexed[["aet_mm", "pet_mm"]].notna().all(axis=1) & (indexed["pet_mm"] > 0.0)
            ebc_valid = indexed[["aet_mm_ebc", "pet_mm"]].notna().all(axis=1) & (indexed["pet_mm"] > 0.0)
            aet_sum = indexed["aet_mm"].where(raw_valid).rolling(window, min_periods=min_periods).sum()
            pet_sum = indexed["pet_mm"].where(raw_valid).rolling(window, min_periods=min_periods).sum()
            aet_ebc_sum = indexed["aet_mm_ebc"].where(ebc_valid).rolling(window, min_periods=min_periods).sum()
            pet_ebc_sum = indexed["pet_mm"].where(ebc_valid).rolling(window, min_periods=min_periods).sum()
            raw_count = raw_valid.astype(float).rolling(window, min_periods=1).sum()
            ebc_count = ebc_valid.astype(float).rolling(window, min_periods=1).sum()

            out = indexed[metadata_columns].copy()
            out["window_days"] = int(window)
            out["window_valid_days"] = raw_count
            out["window_valid_fraction"] = raw_count / float(window)
            out["aet_mm"] = aet_sum
            out["pet_mm"] = pet_sum
            out["esi_raw"] = aet_sum / pet_sum
            out.loc[(raw_count < min_periods) | (pet_sum <= 0.0), ["aet_mm", "pet_mm", "esi_raw"]] = np.nan
            out["aet_mm_ebc"] = aet_ebc_sum
            out["esi_raw_ebc"] = aet_ebc_sum / pet_ebc_sum
            out["window_valid_days_ebc"] = ebc_count
            out["window_valid_fraction_ebc"] = ebc_count / float(window)
            out.loc[(ebc_count < min_periods) | (pet_ebc_sum <= 0.0), ["aet_mm_ebc", "esi_raw_ebc"]] = np.nan
            out = out.reset_index()
            records.append(out)

    result = pd.concat(records, ignore_index=True)
    return result.sort_values([column for column in ("source", "site_id", "window_days", "date") if column in result.columns]).reset_index(drop=True)
