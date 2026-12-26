#!/usr/bin/env python3
"""
Script: step1.7_download_point_series.py
Objective: Download Earth Engine point time series at the 12 OzFlux towers for the tests of the normalisation period and of the input stack.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-12-04
Last updated: 2026-12-04
Inputs: Site table <store>/code/analytic_scripts/0_study_sites.csv; Earth Engine project from the GEE_PROJECT environment variable; collections MODIS/061/MCD43A4, MODIS/061/MOD11A1, ECMWF/ERA5_LAND/DAILY_AGGR, NASA/SMAP/SPL4SMGP/008 and MODIS/061/MOD21A1D.
Outputs: <store>/9_revision2/gee_points/<product>_points.csv
Usage: GEE_PROJECT=<project> python scripts/analysis/step1.7_download_point_series.py [--products mcd43a4 mod11a1 era5land smapl4 mod21a1d]
Dependencies: earthengine-api, pandas
"""

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

from __future__ import annotations

import argparse
import os
import time
from pathlib import Path

import ee
import pandas as pd

# Input and output paths.
BASE_DIR = Path("/scratch/dt1/yy4778/agri_drought")
SITE_CSV = BASE_DIR / "code" / "analytic_scripts" / "0_study_sites.csv"
OUT_DIR = BASE_DIR / "9_revision2" / "gee_points"

# Collection, bands, sampling scale (m) and years of each product.
PRODUCTS = {
    "mcd43a4": {
        "collection": "MODIS/061/MCD43A4",
        "bands": ["Nadir_Reflectance_Band1", "Nadir_Reflectance_Band2"],
        "scale": 463.3127,
        "start_year": 2001,
        "end_year": 2023,
    },
    "mod11a1": {
        "collection": "MODIS/061/MOD11A1",
        "bands": ["LST_Day_1km", "QC_Day"],
        "scale": 926.6254,
        "start_year": 2001,
        "end_year": 2023,
    },
    "era5land": {
        "collection": "ECMWF/ERA5_LAND/DAILY_AGGR",
        "bands": ["volumetric_soil_water_layer_1"],
        "scale": 11132.0,
        "start_year": 2001,
        "end_year": 2023,
    },
    "smapl4": {
        "collection": "NASA/SMAP/SPL4SMGP/008",
        "bands": ["sm_surface"],
        "scale": 9000.0,
        "start_year": 2016,
        "end_year": 2023,
        "chunk_years": 1,
    },
    "mod21a1d": {
        "collection": "MODIS/061/MOD21A1D",
        "bands": ["LST_1KM", "QC"],
        "scale": 926.6254,
        "start_year": 2016,
        "end_year": 2023,
    },
}


# Request several years at one tower, with retries.
def fetch_chunk(product: dict, site: pd.Series, start_year: int, end_year: int) -> pd.DataFrame:
    """Fetch several years of values at one tower location with getRegion."""
    point = ee.Geometry.Point([float(site["lon"]), float(site["lat"])])
    collection = (
        ee.ImageCollection(product["collection"])
        .filterDate(f"{start_year}-01-01", f"{end_year + 1}-01-01")
        .select(product["bands"])
    )
    if product["collection"].startswith("NASA/SMAP"):
        # Keep the two 3-hourly windows that bracket 10:00 local solar time across Australia.
        collection = collection.filter(
            ee.Filter.Or(
                ee.Filter.calendarRange(21, 22, "hour"),
                ee.Filter.calendarRange(0, 1, "hour"),
            )
        )
    last_error = None
    for attempt in range(5):
        try:
            rows = collection.getRegion(point, product["scale"]).getInfo()
            break
        except Exception as error:  # noqa: BLE001
            last_error = error
            time.sleep(10 * (attempt + 1))
    else:
        raise RuntimeError(f"getRegion failed for {site['siteid']} {start_year}: {last_error}")
    frame = pd.DataFrame(rows[1:], columns=rows[0])
    if frame.empty:
        return frame
    frame["siteid"] = site["siteid"]
    frame["time_utc"] = pd.to_datetime(frame["time"], unit="ms", utc=True)
    return frame.drop(columns=["id", "time"])


# Download each requested product for every tower and write one table per product.
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--products", nargs="+", default=list(PRODUCTS))
    args = parser.parse_args()

    project = os.environ.get("GEE_PROJECT")
    if not project:
        raise SystemExit("Set the GEE_PROJECT environment variable.")
    ee.Initialize(project=project)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    sites = pd.read_csv(SITE_CSV)[["sitename", "siteid", "lat", "lon"]]

    for key in args.products:
        product = PRODUCTS[key]
        chunk_years = product.get("chunk_years", 4)
        frames = []
        for _, site in sites.iterrows():
            for start_year in range(product["start_year"], product["end_year"] + 1, chunk_years):
                end_year = min(start_year + chunk_years - 1, product["end_year"])
                frame = fetch_chunk(product, site, start_year, end_year)
                frames.append(frame)
                print(f"{key} {site['siteid']} {start_year}-{end_year}: {len(frame)} rows", flush=True)
        result = pd.concat(frames, ignore_index=True)
        result = result.sort_values(["siteid", "time_utc"])
        result.to_csv(OUT_DIR / f"{key}_points.csv", index=False)
        print(f"Wrote {key}: {len(result)} rows", flush=True)


if __name__ == "__main__":
    main()
