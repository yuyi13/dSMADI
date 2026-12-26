#!/usr/bin/env python3
"""
Script: step4.2_derive_cia_ndvi_vwi.py
Objective: Download Landsat surface reflectance over the Coleambally Irrigation Area, derive NDVI and the vegetation water index (VWI) of each scene, and composite them by month.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-03-26
Last updated: 2026-12-25
Inputs: Google Earth Engine Landsat Collection 2 Level 2 imagery, July 2019 to June 2020, through the downloader of the PySWEB package (https://github.com/yuyi13/PySWEB).
Outputs: YAML configuration, raw and derived GeoTIFFs, monthly NDVI, VWI and true-colour GeoTIFFs and calculation notes (Markdown and LaTeX) in <store>/8_d1650_data.
Usage: python scripts/analysis/step4.2_derive_cia_ndvi_vwi.py [--skip-download] [--overwrite]
Dependencies: numpy, pyyaml, rasterio, pysweb (with earthengine-api)
"""

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.
from __future__ import annotations

import argparse
import re
import subprocess
import sys
import warnings
from dataclasses import dataclass
from datetime import date
from pathlib import Path
from typing import Iterable

import numpy as np
import rasterio
import yaml


# Module of PySWEB that downloads the scenes, and the input, output and note paths.
GEE_DOWNLOADER = "pysweb.io.gee_downloader"
BASE_DIR = Path("/g/data/ym05/agri_drought/8_d1650_data")
CONFIG_DIR = BASE_DIR / "config"
RAW_DIR = BASE_DIR / "raw"
DAILY_NDVI_DIR = BASE_DIR / "daily" / "ndvi"
DAILY_VWI_DIR = BASE_DIR / "daily" / "vwi"
MONTHLY_NDVI_DIR = BASE_DIR / "monthly" / "ndvi"
MONTHLY_VWI_DIR = BASE_DIR / "monthly" / "vwi"
MONTHLY_RGB_DIR = BASE_DIR / "monthly" / "rgb"
DEBRIEF_MD = BASE_DIR / "Landsat_NDVI_VWI_debrief.md"
DEBRIEF_TEX = BASE_DIR / "Landsat_NDVI_VWI_debrief.tex"

# Folders of an earlier naming of the index, which are cleared before new outputs are written.
LEGACY_D1650_DAILY_DIR = BASE_DIR / "daily" / "d1650"
LEGACY_D1650_MONTHLY_DIR = BASE_DIR / "monthly" / "d1650"

# Period, area (west, south, east, north), file name patterns and the Landsat reflectance scaling.
DATE_START = date(2019, 7, 1)
DATE_END_EXCLUSIVE = date(2020, 7, 1)
COORDS = [146.07, -34.74, 146.11, -34.70]
FILENAME_PREFIX = "Landsat_30m"
RAW_PATTERN = re.compile(r"^Landsat_30m_(\d{4}-\d{2}-\d{2})\.tif$")
DERIVED_PATTERN = re.compile(r".*_(\d{8})\.tif$")
REFLECTANCE_SCALE = 0.0000275
REFLECTANCE_OFFSET = -0.2
# OLI band-center wavelengths used to adapt the ETM+/TM-style 1.65 um feature depth.
OLI_B5_CENTER_NM = 864.7
OLI_B6_CENTER_NM = 1608.9
OLI_B7_CENTER_NM = 2200.7
CONTINUUM_WEIGHT = (OLI_B6_CENTER_NM - OLI_B5_CENTER_NM) / (OLI_B7_CENTER_NM - OLI_B5_CENTER_NM)


# Paths of the two products of one scene.
@dataclass(frozen=True)
class DerivedPaths:
    ndvi: Path
    vwi: Path


# Command-line options.
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download Landsat CIA scenes and derive monthly NDVI, VWI, and true-colour products."
    )
    parser.add_argument(
        "--skip-download",
        action="store_true",
        help="Skip the Earth Engine download step and reuse any files already present in the raw directory.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Delete matching raw and derived outputs before rebuilding them.",
    )
    return parser.parse_args()


# Create the output folders.
def ensure_directories() -> None:
    for path in (
        CONFIG_DIR,
        RAW_DIR,
        DAILY_NDVI_DIR,
        DAILY_VWI_DIR,
        MONTHLY_NDVI_DIR,
        MONTHLY_VWI_DIR,
        MONTHLY_RGB_DIR,
    ):
        path.mkdir(parents=True, exist_ok=True)


# First day of each month of the period.
def month_starts(start: date, end_exclusive: date) -> Iterable[date]:
    year = start.year
    month = start.month
    while True:
        current = date(year, month, 1)
        if current >= end_exclusive:
            break
        yield current
        if month == 12:
            year += 1
            month = 1
        else:
            month += 1


# Delete the GeoTIFFs of one folder.
def clear_directory_tifs(path: Path) -> None:
    if not path.exists():
        return
    for tif_path in path.glob("*.tif"):
        tif_path.unlink()


# Clear derived outputs, so that files of different runs are not mixed.
def clear_previous_outputs(overwrite: bool) -> None:
    if not overwrite:
        return

    clear_directory_tifs(RAW_DIR)
    clear_directory_tifs(DAILY_NDVI_DIR)
    clear_directory_tifs(DAILY_VWI_DIR)
    clear_directory_tifs(MONTHLY_NDVI_DIR)
    clear_directory_tifs(MONTHLY_VWI_DIR)
    clear_directory_tifs(MONTHLY_RGB_DIR)

    clear_directory_tifs(LEGACY_D1650_DAILY_DIR)
    clear_directory_tifs(LEGACY_D1650_MONTHLY_DIR)
    for legacy_dir in (LEGACY_D1650_DAILY_DIR, LEGACY_D1650_MONTHLY_DIR):
        try:
            legacy_dir.rmdir()
        except OSError:
            pass


# Settings handed to the downloader.
def build_config() -> dict:
    return {
        "filename_prefix": FILENAME_PREFIX,
        "collections": ["LANDSAT/LC08/C02/T1_L2", "LANDSAT/LC09/C02/T1_L2"],
        "collection": "LANDSAT/LC08/C02/T1_L2",
        "bands": ["SR_B2", "SR_B3", "SR_B4", "SR_B5", "SR_B6", "SR_B7"],
        "scale": 30,
        "out_format": "tif",
        "auth_mode": "browser",
        "max_images": None,
        "cloud_mask": {
            "enabled": True,
            "band": "QA_PIXEL",
            "type": "bits_any",
            "bits": [0, 1, 2, 3, 4, 5],
            "keep": False,
        },
        "postprocess": {
            "maskval_to_na": True,
            "enforce_float32": False,
        },
        "coords": COORDS,
        "download_dir": str(RAW_DIR),
        "start_year": DATE_START.year,
        "start_month": DATE_START.month,
        "start_day": DATE_START.day,
        "end_year": DATE_END_EXCLUSIVE.year,
        "end_month": DATE_END_EXCLUSIVE.month,
        "end_day": DATE_END_EXCLUSIVE.day,
    }


# Save the settings as YAML.
def write_config(config: dict) -> Path:
    config_path = CONFIG_DIR / f"gee_config_{DATE_START.isoformat()}_{DATE_END_EXCLUSIVE.isoformat()}.yaml"
    with config_path.open("w", encoding="utf-8") as f:
        yaml.safe_dump(config, f, sort_keys=False)
    return config_path


# Download the daily scenes.
def run_gee_downloader(config_path: Path) -> None:
    cmd = [sys.executable, "-m", GEE_DOWNLOADER, str(config_path)]
    print(f"[gee] running: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True)


# Downloaded scenes in date order.
def sorted_raw_files() -> list[Path]:
    files = []
    for path in RAW_DIR.glob("*.tif"):
        if RAW_PATTERN.match(path.name):
            files.append(path)
    return sorted(files)


# Date of a downloaded scene.
def scene_date_from_raw(path: Path) -> str:
    match = RAW_PATTERN.match(path.name)
    if not match:
        raise ValueError(f"Unexpected raw filename: {path.name}")
    return match.group(1).replace("-", "")


# Date of a derived file.
def scene_date_from_derived(path: Path) -> str:
    match = DERIVED_PATTERN.match(path.name)
    if not match:
        raise ValueError(f"Unexpected derived filename: {path.name}")
    return match.group(1)


# Band number of each band name.
def band_lookup(src: rasterio.io.DatasetReader) -> dict[str, int]:
    descriptions = list(src.descriptions or [])
    lookup: dict[str, int] = {}
    for idx, name in enumerate(descriptions, start=1):
        if name:
            lookup[name] = idx
    if lookup:
        return lookup
    return {
        "SR_B2": 1,
        "SR_B3": 2,
        "SR_B4": 3,
        "SR_B5": 4,
        "SR_B6": 5,
        "SR_B7": 6,
    }


# One band as surface reflectance.
def read_scaled_band(src: rasterio.io.DatasetReader, band_name: str) -> np.ndarray:
    bands = band_lookup(src)
    if band_name not in bands:
        raise KeyError(f"Band {band_name} not found in {src.name}; available bands: {list(bands)}")
    arr = src.read(bands[band_name], masked=True).astype("float32")
    data = np.asarray(arr.filled(np.nan), dtype="float32")
    finite = np.isfinite(data)
    data[finite] = data[finite] * REFLECTANCE_SCALE + REFLECTANCE_OFFSET
    return data


# GeoTIFF settings of the outputs.
def build_output_profile(
    src: rasterio.io.DatasetReader,
    count: int,
) -> dict:
    profile = src.profile.copy()
    profile.update(
        driver="GTiff",
        count=count,
        dtype="float32",
        nodata=np.nan,
    )
    return profile


# Write bands with their descriptions.
def write_raster(path: Path, array: np.ndarray, profile: dict, descriptions: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    out_array = np.asarray(array, dtype="float32")
    if out_array.ndim == 2:
        out_array = out_array[np.newaxis, :, :]
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(out_array)
        for idx, description in enumerate(descriptions, start=1):
            dst.set_band_description(idx, description)


# Normalised difference vegetation index.
def compute_ndvi(red: np.ndarray, nir: np.ndarray) -> np.ndarray:
    ndvi = np.full(red.shape, np.nan, dtype="float32")
    ndvi_den = nir + red
    ndvi_valid = np.isfinite(nir) & np.isfinite(red) & np.not_equal(ndvi_den, 0.0)
    ndvi[ndvi_valid] = (nir[ndvi_valid] - red[ndvi_valid]) / ndvi_den[ndvi_valid]
    return ndvi


# VWI: depth of the 1.65 um reflectance feature below the line from the near infrared to the 2.2
# um band.
def compute_vwi(nir: np.ndarray, swir1: np.ndarray, swir2: np.ndarray) -> np.ndarray:
    continuum = np.full(nir.shape, np.nan, dtype="float32")
    continuum_valid = np.isfinite(nir) & np.isfinite(swir2)
    continuum[continuum_valid] = (
        nir[continuum_valid] * (1.0 - CONTINUUM_WEIGHT)
        + swir2[continuum_valid] * CONTINUUM_WEIGHT
    )

    vwi = np.full(nir.shape, np.nan, dtype="float32")
    vwi_valid = np.isfinite(swir1) & np.isfinite(continuum) & (continuum > 0.0)
    vwi[vwi_valid] = 1.0 - (swir1[vwi_valid] / continuum[vwi_valid])
    return vwi


# NDVI and VWI of one scene.
def derive_products(raw_path: Path, overwrite: bool) -> DerivedPaths:
    scene_date = scene_date_from_raw(raw_path)
    ndvi_path = DAILY_NDVI_DIR / f"NDVI_Landsat_30m_{scene_date}.tif"
    vwi_path = DAILY_VWI_DIR / f"VWI_Landsat_30m_{scene_date}.tif"
    if not overwrite and ndvi_path.exists() and vwi_path.exists():
        return DerivedPaths(ndvi=ndvi_path, vwi=vwi_path)

    with rasterio.open(raw_path) as src:
        red = read_scaled_band(src, "SR_B4")
        nir = read_scaled_band(src, "SR_B5")
        swir1 = read_scaled_band(src, "SR_B6")
        swir2 = read_scaled_band(src, "SR_B7")
        profile = build_output_profile(src, count=1)

    ndvi = compute_ndvi(red, nir)
    vwi = compute_vwi(nir, swir1, swir2)

    write_raster(ndvi_path, ndvi, profile, ["ndvi"])
    write_raster(vwi_path, vwi, profile, ["vwi"])
    return DerivedPaths(ndvi=ndvi_path, vwi=vwi_path)


# Grid and format of the monthly outputs.
def resolve_template_profiles() -> tuple[dict, dict]:
    for candidate in sorted_raw_files():
        with rasterio.open(candidate) as src:
            single_profile = build_output_profile(src, count=1)
            rgb_profile = build_output_profile(src, count=3)
        return single_profile, rgb_profile
    raise RuntimeError("No template raster is available. Download at least one raw scene first.")


# File name of a monthly composite.
def monthly_output_path(variable: str, month_start: date) -> Path:
    stamp = month_start.strftime("%Y%m")
    if variable == "ndvi":
        return MONTHLY_NDVI_DIR / f"NDVI_Landsat_monthly_{stamp}.tif"
    if variable == "vwi":
        return MONTHLY_VWI_DIR / f"VWI_Landsat_monthly_{stamp}.tif"
    if variable == "rgb":
        return MONTHLY_RGB_DIR / f"TrueColour_Landsat_monthly_{stamp}.tif"
    raise ValueError(f"Unsupported variable: {variable}")


# Derived files of one month.
def collect_daily_files(variable: str, month_start: date) -> list[Path]:
    month_stamp = month_start.strftime("%Y%m")
    base_dir = DAILY_NDVI_DIR if variable == "ndvi" else DAILY_VWI_DIR
    files = []
    for path in base_dir.glob("*.tif"):
        if scene_date_from_derived(path).startswith(month_stamp):
            files.append(path)
    return sorted(files)


# Downloaded scenes of one month.
def collect_raw_files(month_start: date) -> list[Path]:
    month_stamp = month_start.strftime("%Y%m")
    files = []
    for path in sorted_raw_files():
        if scene_date_from_raw(path).startswith(month_stamp):
            files.append(path)
    return files


# Read a single-band GeoTIFF.
def read_single_band(path: Path) -> tuple[np.ndarray, dict]:
    with rasterio.open(path) as src:
        data = src.read(1, masked=True).astype("float32")
        array = np.asarray(data.filled(np.nan), dtype="float32")
        profile = build_output_profile(src, count=1)
    return array, profile


# Monthly median of NDVI or VWI.
def write_monthly_single_band(
    variable: str,
    month_start: date,
    template_profile: dict,
    overwrite: bool,
) -> None:
    out_path = monthly_output_path(variable, month_start)
    if out_path.exists() and not overwrite:
        return

    daily_files = collect_daily_files(variable, month_start)
    if len(daily_files) == 0:
        shape = (template_profile["height"], template_profile["width"])
        write_raster(out_path, np.full(shape, np.nan, dtype="float32"), template_profile, [variable])
        return

    if len(daily_files) == 1:
        array, profile = read_single_band(daily_files[0])
        write_raster(out_path, array, profile, [variable])
        return

    arrays: list[np.ndarray] = []
    profile: dict | None = None
    for path in daily_files:
        array, path_profile = read_single_band(path)
        arrays.append(array)
        if profile is None:
            profile = path_profile
    stack = np.stack(arrays, axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        monthly = np.nanmedian(stack, axis=0).astype("float32")
    write_raster(out_path, monthly, profile or template_profile, [variable])


# Monthly true-colour composite.
def write_monthly_rgb(month_start: date, template_profile: dict, overwrite: bool) -> None:
    out_path = monthly_output_path("rgb", month_start)
    if out_path.exists() and not overwrite:
        return

    raw_files = collect_raw_files(month_start)
    if len(raw_files) == 0:
        shape = (3, template_profile["height"], template_profile["width"])
        write_raster(out_path, np.full(shape, np.nan, dtype="float32"), template_profile, ["red", "green", "blue"])
        return

    red_arrays: list[np.ndarray] = []
    green_arrays: list[np.ndarray] = []
    blue_arrays: list[np.ndarray] = []
    for raw_path in raw_files:
        with rasterio.open(raw_path) as src:
            red_arrays.append(read_scaled_band(src, "SR_B4"))
            green_arrays.append(read_scaled_band(src, "SR_B3"))
            blue_arrays.append(read_scaled_band(src, "SR_B2"))

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        red_monthly = np.nanmedian(np.stack(red_arrays, axis=0), axis=0).astype("float32")
        green_monthly = np.nanmedian(np.stack(green_arrays, axis=0), axis=0).astype("float32")
        blue_monthly = np.nanmedian(np.stack(blue_arrays, axis=0), axis=0).astype("float32")

    rgb_stack = np.stack([red_monthly, green_monthly, blue_monthly], axis=0)
    write_raster(out_path, rgb_stack, template_profile, ["red", "green", "blue"])


# Check the dates of the downloaded scenes.
def verify_raw_dates(raw_files: list[Path]) -> None:
    print(f"[verify] raw download count: {len(raw_files)}", flush=True)
    for path in raw_files:
        print(f"[verify] raw: {path.name}", flush=True)


# Check the number of monthly files.
def verify_monthly_counts() -> None:
    ndvi_count = len(list(MONTHLY_NDVI_DIR.glob("NDVI_Landsat_monthly_*.tif")))
    vwi_count = len(list(MONTHLY_VWI_DIR.glob("VWI_Landsat_monthly_*.tif")))
    rgb_count = len(list(MONTHLY_RGB_DIR.glob("TrueColour_Landsat_monthly_*.tif")))
    print(f"[verify] monthly ndvi count: {ndvi_count}", flush=True)
    print(f"[verify] monthly vwi count: {vwi_count}", flush=True)
    print(f"[verify] monthly rgb count: {rgb_count}", flush=True)


# Recalculate one scene and compare it with the written files.
def verify_scene_recalculation(raw_files: list[Path]) -> None:
    if not raw_files:
        return

    for raw_path in raw_files:
        scene_date = scene_date_from_raw(raw_path)
        derived = DerivedPaths(
            ndvi=DAILY_NDVI_DIR / f"NDVI_Landsat_30m_{scene_date}.tif",
            vwi=DAILY_VWI_DIR / f"VWI_Landsat_30m_{scene_date}.tif",
        )
        with rasterio.open(raw_path) as src:
            red = read_scaled_band(src, "SR_B4")
            nir = read_scaled_band(src, "SR_B5")
            swir1 = read_scaled_band(src, "SR_B6")
            swir2 = read_scaled_band(src, "SR_B7")
        ndvi_expected = compute_ndvi(red, nir)
        vwi_expected = compute_vwi(nir, swir1, swir2)

        with rasterio.open(derived.ndvi) as src:
            ndvi_written = np.asarray(src.read(1, masked=True).filled(np.nan), dtype="float32")
        with rasterio.open(derived.vwi) as src:
            vwi_written = np.asarray(src.read(1, masked=True).filled(np.nan), dtype="float32")

        ndvi_has_data = np.isfinite(ndvi_expected).any() and np.isfinite(ndvi_written).any()
        vwi_has_data = np.isfinite(vwi_expected).any() and np.isfinite(vwi_written).any()
        if not (ndvi_has_data or vwi_has_data):
            continue

        ndvi_diff = np.nanmax(np.abs(ndvi_expected - ndvi_written)) if ndvi_has_data else np.nan
        vwi_diff = np.nanmax(np.abs(vwi_expected - vwi_written)) if vwi_has_data else np.nan
        print(f"[verify] scene {scene_date} ndvi max abs diff: {ndvi_diff:.8f}", flush=True)
        print(f"[verify] scene {scene_date} vwi max abs diff: {vwi_diff:.8f}", flush=True)
        return

    print("[verify] no raw scene contained finite NDVI or VWI values after masking; scene diff check skipped.", flush=True)


# Recalculate the median of July 2019 and compare it with the written file.
def verify_month_median() -> None:
    month_start = date(2019, 7, 1)
    daily_files = collect_daily_files("ndvi", month_start)
    if len(daily_files) < 2:
        print("[verify] July 2019 has fewer than 2 NDVI daily files; median aggregation check skipped.", flush=True)
        return
    arrays = [read_single_band(path)[0] for path in daily_files]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        expected = np.nanmedian(np.stack(arrays, axis=0), axis=0).astype("float32")
    monthly_path = monthly_output_path("ndvi", month_start)
    with rasterio.open(monthly_path) as src:
        written = np.asarray(src.read(1, masked=True).filled(np.nan), dtype="float32")
    diff = np.nanmax(np.abs(expected - written))
    print(f"[verify] July 2019 NDVI monthly median max abs diff: {diff:.8f}", flush=True)


# Write the calculation notes.
def write_debrief_files() -> None:
    md_text = f"""# CIA Landsat NDVI, VWI, and True-Colour Debrief

## Scope

- AOI: CIA/Yanco subset with extent `{COORDS}`
- Monthly window: `{DATE_START.isoformat()}` to `{(DATE_END_EXCLUSIVE.replace(day=1)).isoformat()}` shown as July 2019 to June 2020
- GEE collections requested by the workflow: `LANDSAT/LC08/C02/T1_L2` and `LANDSAT/LC09/C02/T1_L2`
- Note: the current monthly window predates the Landsat 9 mission, so only one contributing Landsat collection supplies scenes in this run even though the workflow is configured for both collections

## Surface Reflectance Scaling

For every reflective band, scaled surface reflectance is computed as

$$
\\rho_\\lambda = 0.0000275 \\times DN_\\lambda - 0.2
$$

where $DN_\\lambda$ is the Landsat Collection 2 Level-2 integer pixel value and $\\rho_\\lambda$ is the scaled reflectance.

## NDVI

NDVI is computed from red and near-infrared reflectance:

$$
\\mathrm{{NDVI}} = \\frac{{\\rho_{{\\mathrm{{NIR}}}} - \\rho_{{\\mathrm{{Red}}}}}}{{\\rho_{{\\mathrm{{NIR}}}} + \\rho_{{\\mathrm{{Red}}}}}}
$$

Using Landsat OLI/OLI-2 bands:

$$
\\rho_{{\\mathrm{{Red}}}} = \\rho_{{B4}}, \\qquad \\rho_{{\\mathrm{{NIR}}}} = \\rho_{{B5}}
$$

## Vegetation Water Index (VWI)

The 1.65 $\\mu$m feature depth is carried forward here as a vegetation water index (VWI). The continuum is defined between Landsat OLI NIR and SWIR2, and evaluated at SWIR1.

The continuum weight is

$$
c = \\frac{{1608.9 - 864.7}}{{2200.7 - 864.7}} = {CONTINUUM_WEIGHT:.6f}
$$

The continuum reflectance at SWIR1 is

$$
R_c = \\rho_{{B5}} (1-c) + \\rho_{{B7}} c
$$

Continuum-removed reflectance is

$$
R_\\infty = \\frac{{\\rho_{{B6}}}}{{R_c}}
$$

and the vegetation water index is

$$
\\mathrm{{VWI}} = 1 - R_\\infty
$$

In band-name form:

$$
\\mathrm{{VWI}} = 1 - \\frac{{\\rho_{{B6}}}}{{\\rho_{{B5}} (1-c) + \\rho_{{B7}} c}}
$$

Pixels are set to `NA` whenever any required band is missing or $R_c \\le 0$.

## Monthly Composites

For NDVI and VWI, the monthly product is the per-pixel median across all valid daily scenes in that month:

$$
X_m(x, y) = \\operatorname{{median}}_{{t \\in m}} X_t(x, y)
$$

where $X$ is either NDVI or VWI.

For true-colour imagery, each display band is composited independently using the same monthly median operator:

$$
R_m = \\operatorname{{median}}_{{t \\in m}} \\rho_{{B4,t}}, \\qquad
G_m = \\operatorname{{median}}_{{t \\in m}} \\rho_{{B3,t}}, \\qquad
B_m = \\operatorname{{median}}_{{t \\in m}} \\rho_{{B2,t}}
$$

The plotting script displays the monthly true-colour row from these median reflectance bands. For display only, the RGB bands are clamped to a practical reflectance range before plotting.

## Outputs

- Daily NDVI: `daily/ndvi/NDVI_Landsat_30m_YYYYMMDD.tif`
- Daily VWI: `daily/vwi/VWI_Landsat_30m_YYYYMMDD.tif`
- Monthly NDVI: `monthly/ndvi/NDVI_Landsat_monthly_YYYYMM.tif`
- Monthly VWI: `monthly/vwi/VWI_Landsat_monthly_YYYYMM.tif`
- Monthly true colour: `monthly/rgb/TrueColour_Landsat_monthly_YYYYMM.tif`
"""

    tex_text = f"""\\section{{CIA Landsat NDVI, VWI, and True-Colour Debrief}}

\\subsection{{Scope}}

The workflow is configured for the CIA/Yanco subset with extent $[{COORDS[0]}, {COORDS[1]}, {COORDS[2]}, {COORDS[3]}]$ and a monthly plotting window from July 2019 to June 2020. The configured Earth Engine collections are \\texttt{{LANDSAT/LC08/C02/T1\\_L2}} and \\texttt{{LANDSAT/LC09/C02/T1\\_L2}}. Because this window predates the Landsat 9 mission, only one of these configured collections contributes scenes in the current run, but the workflow naming is kept generic as ``Landsat''.

\\subsection{{Surface Reflectance Scaling}}

For each reflective band,

\\[
\\rho_\\lambda = 0.0000275 \\times DN_\\lambda - 0.2
\\]

where $DN_\\lambda$ is the integer Collection 2 Level-2 pixel value and $\\rho_\\lambda$ is the scaled surface reflectance.

\\subsection{{NDVI}}

NDVI is computed as

\\[
\\mathrm{{NDVI}} = \\frac{{\\rho_{{\\mathrm{{NIR}}}} - \\rho_{{\\mathrm{{Red}}}}}}{{\\rho_{{\\mathrm{{NIR}}}} + \\rho_{{\\mathrm{{Red}}}}}}
\\]

with Landsat band mapping

\\[
\\rho_{{\\mathrm{{Red}}}} = \\rho_{{B4}}, \\qquad \\rho_{{\\mathrm{{NIR}}}} = \\rho_{{B5}}.
\\]

\\subsection{{Vegetation Water Index (VWI)}}

The ETM+/TM-style 1.65~\\textmu m absorption depth is adapted here to OLI/OLI-2 as a vegetation water index (VWI). The continuum weight is

\\[
c = \\frac{{1608.9 - 864.7}}{{2200.7 - 864.7}} = {CONTINUUM_WEIGHT:.6f}.
\\]

The continuum reflectance at SWIR1 is

\\[
R_c = \\rho_{{B5}} (1-c) + \\rho_{{B7}} c
\\]

and the continuum-removed reflectance is

\\[
R_\\infty = \\frac{{\\rho_{{B6}}}}{{R_c}}.
\\]

The vegetation water index is then

\\[
\\mathrm{{VWI}} = 1 - R_\\infty = 1 - \\frac{{\\rho_{{B6}}}}{{\\rho_{{B5}} (1-c) + \\rho_{{B7}} c}}.
\\]

Pixels are set to missing whenever any required band is missing or $R_c \\le 0$.

\\subsection{{Monthly Composites}}

For NDVI and VWI, the monthly product is the per-pixel median across all valid daily scenes in month $m$:

\\[
X_m(x, y) = \\operatorname{{median}}_{{t \\in m}} X_t(x, y)
\\]

where $X$ is either NDVI or VWI.

For monthly true-colour imagery, each display band is composited independently:

\\[
R_m = \\operatorname{{median}}_{{t \\in m}} \\rho_{{B4,t}}, \\qquad
G_m = \\operatorname{{median}}_{{t \\in m}} \\rho_{{B3,t}}, \\qquad
B_m = \\operatorname{{median}}_{{t \\in m}} \\rho_{{B2,t}}.
\\]

The plotting script uses these monthly median bands for the true-colour row and applies a display-only clamp before plotting.
"""

    DEBRIEF_MD.write_text(md_text, encoding="utf-8")
    DEBRIEF_TEX.write_text(tex_text, encoding="utf-8")
    print(f"[docs] wrote {DEBRIEF_MD}", flush=True)
    print(f"[docs] wrote {DEBRIEF_TEX}", flush=True)


# Run the download, derivation, compositing and checks.
def main() -> None:
    args = parse_args()
    ensure_directories()
    clear_previous_outputs(args.overwrite)

    config = build_config()
    config_path = write_config(config)
    print(f"[config] wrote {config_path}", flush=True)

    if not args.skip_download:
        run_gee_downloader(config_path)

    raw_files = sorted_raw_files()
    if not raw_files:
        raise RuntimeError(f"No raw Landsat files were found in {RAW_DIR}")

    verify_raw_dates(raw_files)

    for raw_path in raw_files:
        derive_products(raw_path, overwrite=args.overwrite)

    single_template_profile, rgb_template_profile = resolve_template_profiles()
    for month_start in month_starts(DATE_START, DATE_END_EXCLUSIVE):
        write_monthly_single_band("ndvi", month_start, single_template_profile, overwrite=args.overwrite)
        write_monthly_single_band("vwi", month_start, single_template_profile, overwrite=args.overwrite)
        write_monthly_rgb(month_start, rgb_template_profile, overwrite=args.overwrite)

    verify_monthly_counts()
    verify_scene_recalculation(raw_files)
    verify_month_median()
    write_debrief_files()
    print("[done] CIA Landsat NDVI, VWI, and true-colour products are ready.", flush=True)


if __name__ == "__main__":
    main()
