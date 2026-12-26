"""
Script: io_fluxnet.py
Objective: Read half-hourly or hourly FLUXNET tables into the common format of tower records.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-05
Last updated: 2026-12-25
Inputs: FLUXNET ZIP files with a FLUXMET_HH or FLUXMET_HR table, and the name and coordinates of the site.
Outputs: Sub-daily tower records for the aggregation.
Usage: Import read_fluxnet_site.
Dependencies: numpy, pandas
"""

from __future__ import annotations

from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

from flux_esi.archives import sub_daily_member


def _read_fluxnet_csv(path: Path) -> pd.DataFrame:
    with ZipFile(path) as archive:
        member = sub_daily_member(archive.namelist())
        if member is None:
            raise FileNotFoundError(f"No FLUXMET_HH or FLUXMET_HR table in {path}")
        with archive.open(member) as handle:
            frame = pd.read_csv(handle)
    return frame.replace(-9999, np.nan)


def _apply_qc(frame: pd.DataFrame, values: pd.Series, qc: str | None) -> pd.Series:
    if qc is None or qc not in frame.columns:
        return values
    flags = pd.to_numeric(frame[qc], errors="coerce")
    return values.where(flags <= 1.0)


def _prefer(
    frame: pd.DataFrame,
    primary: str,
    fallback: str | None = None,
    qc: str | None = None,
    fallback_qc: str | None = None,
) -> pd.Series:
    if primary in frame.columns:
        values = pd.to_numeric(frame[primary], errors="coerce")
    else:
        values = pd.Series(np.nan, index=frame.index, dtype=float)
    values = _apply_qc(frame, values, qc)
    if fallback is not None and fallback in frame.columns:
        fallback_values = pd.to_numeric(frame[fallback], errors="coerce")
        fallback_values = _apply_qc(frame, fallback_values, fallback_qc)
        values = values.fillna(fallback_values)
    return values


def _net_radiation(frame: pd.DataFrame) -> pd.Series:
    if "NETRAD" in frame.columns:
        values = pd.to_numeric(frame["NETRAD"], errors="coerce")
    else:
        values = pd.Series(np.nan, index=frame.index, dtype=float)
    required = ("SW_IN_F", "SW_OUT", "LW_IN_F", "LW_OUT")
    if all(column in frame.columns for column in required):
        reconstructed = (
            pd.to_numeric(frame["SW_IN_F"], errors="coerce")
            - pd.to_numeric(frame["SW_OUT"], errors="coerce")
            + pd.to_numeric(frame["LW_IN_F"], errors="coerce")
            - pd.to_numeric(frame["LW_OUT"], errors="coerce")
        )
        values = values.fillna(reconstructed)
    return values


def _vpd_hpa_to_kpa(values: pd.Series) -> pd.Series:
    """Convert the FLUXNET VPD standard unit from hPa to kPa."""
    return pd.to_numeric(values, errors="coerce") / 10.0


def read_fluxnet_site(path: Path, site: pd.Series) -> pd.DataFrame:
    """Read the sub-daily table of one FLUXNET archive and standardize its variables."""
    raw = _read_fluxnet_csv(path)
    frame = pd.DataFrame()
    frame["timestamp"] = pd.to_datetime(raw["TIMESTAMP_START"].astype(str), format="%Y%m%d%H%M")
    frame["le_w_m2"] = _prefer(raw, "LE_F_MDS", qc="LE_F_MDS_QC")
    frame["le_corr_w_m2"] = _prefer(raw, "LE_CORR")
    frame["h_w_m2"] = _prefer(raw, "H_F_MDS", qc="H_F_MDS_QC")
    frame["h_corr_w_m2"] = _prefer(raw, "H_CORR")
    frame["rn_w_m2"] = _net_radiation(raw)
    frame["g_w_m2"] = _prefer(raw, "G_F_MDS", qc="G_F_MDS_QC")
    frame["ta_c"] = _prefer(raw, "TA_F", "TA_F_MDS", "TA_F_QC", "TA_F_MDS_QC")
    frame["vpd_kpa"] = _vpd_hpa_to_kpa(
        _prefer(raw, "VPD_F", "VPD_F_MDS", "VPD_F_QC", "VPD_F_MDS_QC")
    )
    frame["pressure_kpa"] = _prefer(raw, "PA_F", "PA", "PA_F_QC")
    frame["wind_m_s"] = _prefer(raw, "WS_F", "WS", "WS_F_QC")
    frame["precip_mm"] = _prefer(raw, "P_F", "P", "P_F_QC")
    frame["source_file"] = str(path)
    frame["source"] = "fluxnet"
    frame["site_id"] = str(site["site_id"])
    frame["site_name"] = str(site["site_name"])
    frame["lat"] = float(site["lat"])
    frame["lon"] = float(site["lon"])
    frame["rn_reconstructed_from_sw_lw"] = "NETRAD" not in raw.columns
    return frame.sort_values("timestamp").reset_index(drop=True)
