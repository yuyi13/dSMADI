"""
Script: io_ozflux.py
Objective: Read OzFlux Level 3 files into the common format of tower records.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: OzFlux Level 3 NetCDF files and the table of the Australian sites.
Outputs: Sub-daily tower records for the aggregation.
Usage: Import read_ozflux_site.
Dependencies: numpy, pandas, xarray
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import xarray as xr

from flux_esi.physics import parse_height_m, wind_speed_to_2m


OZFLUX_CANDIDATES = {
    "le_w_m2": ("Fe", "Fe_CR3"),
    "h_w_m2": ("Fh", "Fh_CR3"),
    "rn_w_m2": ("Fn",),
    "g_w_m2": ("Fg",),
    "ta_c": ("Ta",),
    "vpd_kpa": ("VPD",),
    "pressure_kpa": ("ps",),
    "wind_m_s": ("Ws",),
    "precip_mm": ("Precip",),
}


def _values_1d(dataset: xr.Dataset, candidates: tuple[str, ...]) -> tuple[np.ndarray, str | None]:
    for name in candidates:
        if name in dataset:
            values = np.asarray(dataset[name].values).squeeze().astype(float)
            values[(values <= -9000.0) | (values >= 1.0e20)] = np.nan
            return values, name
    length = int(dataset.sizes["time"])
    return np.full(length, np.nan), None


def _qc_values_1d(dataset: xr.Dataset, variable_name: str | None) -> np.ndarray:
    if variable_name is None:
        return np.full(int(dataset.sizes["time"]), np.nan)
    qc_name = f"{variable_name}_QCFlag"
    if qc_name not in dataset:
        return np.full(int(dataset.sizes["time"]), np.nan)
    values = np.asarray(dataset[qc_name].values).squeeze().astype(float)
    values[(values <= -9000.0) | (values >= 1.0e20)] = np.nan
    return values


def _get_attr(dataset: xr.Dataset, variable_name: str | None, attr_name: str) -> Any:
    if variable_name is None or variable_name not in dataset:
        return None
    return dataset[variable_name].attrs.get(attr_name)


def _read_one_file(path: Path, site: pd.Series) -> pd.DataFrame:
    with xr.open_dataset(path, decode_times=True) as dataset:
        timestamps = pd.to_datetime(dataset["time"].values)
        frame = pd.DataFrame({"timestamp": timestamps})
        used: dict[str, str | None] = {}
        for output_name, candidates in OZFLUX_CANDIDATES.items():
            values, variable_name = _values_1d(dataset, candidates)
            frame[output_name] = values
            used[output_name] = variable_name
            frame[f"{output_name}_qc_flag"] = _qc_values_1d(dataset, variable_name)

        wind_height = parse_height_m(_get_attr(dataset, used["wind_m_s"], "height"))
        frame["wind_measurement_height_m"] = wind_height
        frame["wind_m_s"] = wind_speed_to_2m(frame["wind_m_s"].to_numpy(), wind_height)
        frame["wind_standardized_to_2m"] = wind_height is not None and not np.isclose(wind_height, 2.0)
        frame["source_file"] = str(path)
        frame["source"] = "ozflux_l3"
        frame["site_name"] = str(site["sitename"])
        frame["site_id"] = str(site.get("siteid", site["sitename"]))
        frame["lat"] = float(site["lat"])
        frame["lon"] = float(site["lon"])
        for output_name, variable_name in used.items():
            frame[f"{output_name}_source_var"] = variable_name
    return frame


def read_ozflux_site(paths: list[Path], site: pd.Series) -> pd.DataFrame:
    """Read and concatenate one OzFlux site's L3 files."""
    frames = [_read_one_file(path, site) for path in sorted(paths)]
    if not frames:
        return pd.DataFrame()
    combined = pd.concat(frames, ignore_index=True)
    combined = combined.sort_values("timestamp").drop_duplicates("timestamp", keep="last")
    return combined.reset_index(drop=True)
