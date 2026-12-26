#!/usr/bin/env python3
"""
Script: step8.1_download_true_colour_chips.py
Objective: Download Landsat 8 and 9 true-colour composites of the 5 km display windows at the three northern-hemisphere sites, for the event period or for July.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-08-23
Last updated: 2026-12-25
Inputs: Site table, settings and paths file of the global pipeline (pipeline/global/), the selected windows of step 8.2, Earth Engine credentials and Landsat Collection 2 Level 2 imagery.
Outputs: RGB GeoTIFF chips and a CSV manifest of each period under the chosen output folder.
Usage: python scripts/analysis/step8.1_download_true_colour_chips.py [--mode event|july] [--sites SITE ...] [--window-path CSV] [--output-root DIR] [--overwrite]
Dependencies: earthengine-api, numpy, rasterio, requests, pyyaml; global_common (pipeline/global/functions/)
"""

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from datetime import date, timedelta
from pathlib import Path
import sys

import ee
import numpy as np
import rasterio


# Modules and settings of the global pipeline.
SCRIPT_ROOT = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_ROOT.parents[1]
GLOBAL_ROOT = REPO_ROOT / "pipeline" / "global"
sys.path.insert(0, str(GLOBAL_ROOT / "functions"))

from global_common import (  # noqa: E402
    atomic_write_csv,
    earth_engine_project,
    get_site,
    load_config,
    stream_download,
    target_landsat_wrs,
)


CONFIG_PATH = GLOBAL_ROOT / "workflow_config.yaml"
DEFAULT_OUTPUT_ROOT = (
    Path("/g/data/ym05/agri_drought/global_transferability/reference")
    / "true_colour"
)
DEFAULT_WINDOW_PATH = (
    Path("/g/data/ym05/agri_drought/global_transferability/evaluation/modis")
    / "drought_story_spatial_windows.csv"
)
# Chip size, export resolution and processing version.
CHIP_HALF_SIZE_M = 2500.0
EXPORT_SCALE_M = 30
NO_DATA_VALUE = -9999.0
PROCESSING_VERSION = "landsat89_period_median_true_colour_v3_spatial_search"


# Site and period of one composite.
@dataclass(frozen=True)
class EventSpec:
    """One figure event and its projected display footprint."""

    site_id: str
    start: date
    end: date
    utm_epsg: int

    def output_path(self, output_root: Path) -> Path:
        """Return this event's true-colour output path under one root."""
        return output_root / (
            f"landsat89_true_colour_{self.site_id}_"
            f"{self.start:%Y%m%d}_{self.end:%Y%m%d}.tif"
        )


# Event periods.
EVENTS = (
    EventSpec("CH-Oe2", date(2022, 1, 1), date(2022, 12, 31), 32632),
    EventSpec("US-Mo3", date(2023, 1, 1), date(2023, 12, 31), 32615),
    EventSpec("CN-Dmn", date(2021, 1, 1), date(2021, 12, 31), 32647),
)

# July periods.
JULY_EVENTS = (
    EventSpec("CH-Oe2", date(2022, 7, 1), date(2022, 7, 31), 32632),
    EventSpec("US-Mo3", date(2023, 7, 1), date(2023, 7, 31), 32615),
    EventSpec("CN-Dmn", date(2021, 7, 1), date(2021, 7, 31), 32647),
)


# Command-line options.
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(
        description=(
            "Download cloud-masked Landsat 8/9 RGB event composites for the "
            "global dSMADI drought-propagation figure."
        )
    )
    parser.add_argument(
        "--mode",
        choices=("event", "july"),
        default="event",
        help="Composite the full figure event (default) or its July example.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace existing GeoTIFF outputs.",
    )
    parser.add_argument(
        "--gee-project",
        default=None,
        help="Override the Earth Engine project of the paths file.",
    )
    parser.add_argument(
        "--sites",
        nargs="+",
        choices=tuple(event.site_id for event in EVENTS),
        default=None,
        help="Limit downloads to selected sites; defaults to all figure sites.",
    )
    parser.add_argument(
        "--window-path",
        type=Path,
        default=DEFAULT_WINDOW_PATH,
        help="Spatial-window CSV used to define the 5 km export centres.",
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
        help="Directory for GeoTIFFs and the manifest.",
    )
    return parser.parse_args()


# Read the selected windows.
def load_spatial_windows(
    events: tuple[EventSpec, ...],
    window_path: Path,
) -> dict[str, dict[str, float]]:
    """Read selected projected window centres keyed by site ID."""

    with window_path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    windows = {
        row["site_id"]: {
            "centre_easting_m": float(row["centre_easting_m"]),
            "centre_northing_m": float(row["centre_northing_m"]),
            "offset_easting_m": float(row["offset_easting_m"]),
            "offset_northing_m": float(row["offset_northing_m"]),
            "cropland_fraction": float(row["cropland_fraction"]),
            "mean_finite_fraction": float(
                row["monthly_mean_finite_fraction"]
            ),
        }
        for row in rows
    }
    missing = [event.site_id for event in events if event.site_id not in windows]
    if missing:
        raise ValueError(f"Missing selected spatial windows: {', '.join(missing)}")
    return windows


# Region of one chip.
def event_region(
    event: EventSpec,
    centre_easting_m: float,
    centre_northing_m: float,
) -> ee.Geometry:
    """Create the selected 5 km square footprint in the site's UTM CRS."""

    target_crs = f"EPSG:{event.utm_epsg}"
    return ee.Geometry.Rectangle(
        coords=[
            centre_easting_m - CHIP_HALF_SIZE_M,
            centre_northing_m - CHIP_HALF_SIZE_M,
            centre_easting_m + CHIP_HALF_SIZE_M,
            centre_northing_m + CHIP_HALF_SIZE_M,
        ],
        proj=target_crs,
        geodesic=False,
    )


# Mask clouds and convert to surface reflectance.
def mask_and_scale_landsat(image: ee.Image) -> ee.Image:
    """Apply Landsat C2 L2 QA masks and scale RGB surface reflectance."""

    qa = image.select("QA_PIXEL")
    clear = (
        qa.bitwiseAnd(1 << 0).eq(0)
        .And(qa.bitwiseAnd(1 << 1).eq(0))
        .And(qa.bitwiseAnd(1 << 2).eq(0))
        .And(qa.bitwiseAnd(1 << 3).eq(0))
        .And(qa.bitwiseAnd(1 << 4).eq(0))
        .And(qa.bitwiseAnd(1 << 5).eq(0))
    )
    not_saturated = image.select("QA_RADSAT").eq(0)
    rgb = (
        image.select(["SR_B4", "SR_B3", "SR_B2"], ["red", "green", "blue"])
        .multiply(0.0000275)
        .add(-0.2)
    )
    return rgb.updateMask(clear).updateMask(not_saturated).copyProperties(
        image,
        ["system:time_start"],
    )


# Landsat 8 and 9 scenes of one period and region.
def event_collection(event: EventSpec, region: ee.Geometry) -> ee.ImageCollection:
    """Build the merged Landsat 8/9 event collection for the configured WRS scene."""

    config = load_config(CONFIG_PATH)
    site = get_site(Path(config["paths"]["site_table"]), event.site_id)
    wrs_path, wrs_row = target_landsat_wrs(site)
    end_exclusive = event.end + timedelta(days=1)
    filters = ee.Filter.And(
        ee.Filter.date(event.start.isoformat(), end_exclusive.isoformat()),
        ee.Filter.bounds(region),
        ee.Filter.eq("PROCESSING_LEVEL", "L2SP"),
        ee.Filter.eq("WRS_PATH", wrs_path),
        ee.Filter.eq("WRS_ROW", wrs_row),
    )
    landsat8 = ee.ImageCollection("LANDSAT/LC08/C02/T1_L2").filter(filters)
    landsat9 = ee.ImageCollection("LANDSAT/LC09/C02/T1_L2").filter(filters)
    return landsat8.merge(landsat9).map(mask_and_scale_landsat)


# Rewrite the downloaded file with a common format and report its coverage.
def normalize_download(download_path: Path, output_path: Path) -> dict[str, object]:
    """Rewrite the downloaded image with explicit nodata, compression, and metadata."""

    with rasterio.open(download_path) as source:
        data = source.read().astype(np.float32)
        profile = source.profile.copy()
        descriptions = list(source.descriptions)
    invalid_pixels = np.any(
        ~np.isfinite(data) | (data == NO_DATA_VALUE),
        axis=0,
    )
    data[:, invalid_pixels] = NO_DATA_VALUE
    profile.update(
        driver="GTiff",
        dtype="float32",
        count=3,
        nodata=NO_DATA_VALUE,
        compress="DEFLATE",
        predictor=3,
    )
    temporary_path = output_path.with_suffix(".tmp.tif")
    with rasterio.open(temporary_path, "w", **profile) as target:
        target.write(data)
        target.descriptions = tuple(
            description or name
            for description, name in zip(descriptions, ("red", "green", "blue"))
        )
        target.update_tags(processing_version=PROCESSING_VERSION)
    temporary_path.replace(output_path)
    finite = np.all(np.isfinite(data) & (data != NO_DATA_VALUE), axis=0)
    return {
        "width": profile["width"],
        "height": profile["height"],
        "crs": str(profile["crs"]),
        "finite_fraction": float(finite.mean()),
    }


# Composite, download and record one site.
def download_event(
    event: EventSpec,
    windows: dict[str, dict[str, float]],
    overwrite: bool,
    output_root: Path,
) -> dict[str, object]:
    """Download and validate one event-period RGB composite."""

    window = windows[event.site_id]
    region = event_region(
        event,
        window["centre_easting_m"],
        window["centre_northing_m"],
    )
    collection = event_collection(event, region)
    collection_count = int(collection.size().getInfo())
    if collection_count == 0:
        raise RuntimeError(f"No Landsat 8/9 scenes found for {event.site_id}.")

    output_path = event.output_path(output_root)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.exists() and not overwrite:
        with rasterio.open(output_path) as source:
            data = source.read(masked=True)
            valid = ~np.any(np.ma.getmaskarray(data), axis=0)
            metadata = {
                "width": source.width,
                "height": source.height,
                "crs": str(source.crs),
                "finite_fraction": float(valid.mean()),
            }
        status = "existing"
    else:
        composite = collection.median().clip(region).unmask(NO_DATA_VALUE).toFloat()
        download_url = composite.getDownloadURL(
            {
                "name": output_path.stem,
                "region": region,
                "crs": f"EPSG:{event.utm_epsg}",
                "scale": EXPORT_SCALE_M,
                "format": "GEO_TIFF",
                "filePerBand": False,
            }
        )
        raw_path = output_path.with_suffix(".download.tif")
        try:
            stream_download(download_url, raw_path)
            metadata = normalize_download(raw_path, output_path)
        finally:
            raw_path.unlink(missing_ok=True)
        status = "downloaded"

    print(
        f"{event.site_id}: {status}; scenes={collection_count}; "
        f"finite={metadata['finite_fraction']:.3f}; {output_path}",
        flush=True,
    )
    return {
        "site_id": event.site_id,
        "start": event.start.isoformat(),
        "end": event.end.isoformat(),
        "datasets": "LANDSAT/LC08/C02/T1_L2;LANDSAT/LC09/C02/T1_L2",
        "bands": "SR_B4;SR_B3;SR_B2",
        "qa_mask": "QA_PIXEL bits 0-5 clear; QA_RADSAT = 0",
        "scale_factor": "0.0000275; offset=-0.2",
        "composite": "pixel-wise median",
        "scene_count": collection_count,
        "utm_epsg": event.utm_epsg,
        "centre_easting_m": window["centre_easting_m"],
        "centre_northing_m": window["centre_northing_m"],
        "offset_easting_m": window["offset_easting_m"],
        "offset_northing_m": window["offset_northing_m"],
        "cropland_fraction": window["cropland_fraction"],
        "monthly_mean_finite_fraction": window["mean_finite_fraction"],
        "export_scale_m": EXPORT_SCALE_M,
        "width": metadata["width"],
        "height": metadata["height"],
        "crs": metadata["crs"],
        "nodata": NO_DATA_VALUE,
        "finite_fraction": metadata["finite_fraction"],
        "processing_version": PROCESSING_VERSION,
        "status": status,
        "output_path": str(output_path),
    }


# Process the requested sites and write the manifest.
def main() -> int:
    """Download all true-colour chips and write their manifest."""

    args = parse_args()
    config = load_config(CONFIG_PATH)
    project = earth_engine_project(config, args.gee_project)
    ee.Initialize(project=project)
    all_events = EVENTS if args.mode == "event" else JULY_EVENTS
    selected_sites = set(args.sites or [event.site_id for event in all_events])
    events = tuple(
        event for event in all_events if event.site_id in selected_sites
    )
    windows = load_spatial_windows(events, args.window_path)
    rows = [
        download_event(event, windows, args.overwrite, args.output_root)
        for event in events
    ]
    manifest_path = args.output_root / (
        "landsat89_true_colour_manifest.csv"
        if args.mode == "event"
        else "landsat89_true_colour_july_manifest.csv"
    )
    atomic_write_csv(rows, manifest_path, list(rows[0].keys()))
    print(f"Wrote: {manifest_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
