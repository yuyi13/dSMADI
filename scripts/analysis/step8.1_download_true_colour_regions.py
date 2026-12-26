#!/usr/bin/env python3
"""
Script: step8.1_download_true_colour_regions.py
Objective: Download Landsat 8 and 9 true-colour composites of the full one-degree regions around the three northern-hemisphere sites for the event periods.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-08-25
Last updated: 2026-12-25
Inputs: Site table, settings and paths file of the global pipeline (pipeline/global/), Earth Engine credentials and Landsat Collection 2 Level 2 imagery.
Outputs: Cloud-masked RGB GeoTIFF composites and a CSV manifest under the full-region true-colour folder.
Usage: python scripts/analysis/step8.1_download_true_colour_regions.py [--sites SITE ...] [--overwrite]
Dependencies: earthengine-api, numpy, rasterio; global_common (pipeline/global/functions/)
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
from rasterio.enums import Resampling


# Modules and settings of the global pipeline.
SCRIPT_ROOT = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_ROOT.parents[1]
GLOBAL_ROOT = REPO_ROOT / "pipeline" / "global"
sys.path.insert(0, str(GLOBAL_ROOT / "functions"))

from global_common import (  # noqa: E402
    atomic_write_csv,
    earth_engine_project,
    load_config,
    stream_download,
)


CONFIG_PATH = GLOBAL_ROOT / "workflow_config.yaml"
SITE_PATH = GLOBAL_ROOT / "config" / "sites.csv"
DEFAULT_OUTPUT_ROOT = (
    Path("/g/data/ym05/agri_drought/global_transferability/reference")
    / "true_colour_full_regions"
)
# Export resolution, scaling and processing version.
EXPORT_SCALE_M = 60
REFLECTANCE_SCALE = 10000
NO_DATA_VALUE = -9999
PROCESSING_VERSION = "landsat89_event_median_true_colour_full_region_v1"


# Site and period of one composite.
@dataclass(frozen=True)
class EventSpec:
    """One drought event and its preferred projected output CRS."""

    site_id: str
    start: date
    end: date
    utm_epsg: int

    def output_path(self, output_root: Path) -> Path:
        """Return the full-region RGB output path for this event."""

        return output_root / (
            f"landsat89_true_colour_full_{self.site_id}_"
            f"{self.start:%Y%m%d}_{self.end:%Y%m%d}.tif"
        )


# Event periods.
EVENTS = (
    EventSpec("CH-Oe2", date(2022, 1, 1), date(2022, 12, 31), 32632),
    EventSpec("US-Mo3", date(2023, 1, 1), date(2023, 12, 31), 32615),
    EventSpec("CN-Dmn", date(2021, 1, 1), date(2021, 12, 31), 32647),
)


# Command-line options.
def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(
        description=(
            "Download annual Landsat true-colour composites for the full "
            "configured regions around the global dSMADI sites."
        )
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace existing full-region GeoTIFF outputs.",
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
        help="Limit downloads to selected sites; defaults to all three.",
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
        help="Directory for GeoTIFFs and the provenance manifest.",
    )
    return parser.parse_args()


# Read the region bounds.
def load_site_bounds(site_path: Path) -> dict[str, dict[str, float]]:
    """Read the configured full-region bounds keyed by site ID."""

    with site_path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    return {
        row["site_id"]: {
            "min_lon": float(row["min_lon"]),
            "min_lat": float(row["min_lat"]),
            "max_lon": float(row["max_lon"]),
            "max_lat": float(row["max_lat"]),
        }
        for row in rows
    }


# Region geometry.
def full_region(bounds: dict[str, float]) -> ee.Geometry:
    """Construct the configured WGS84 rectangular region."""

    return ee.Geometry.Rectangle(
        coords=[
            bounds["min_lon"],
            bounds["min_lat"],
            bounds["max_lon"],
            bounds["max_lat"],
        ],
        proj="EPSG:4326",
        geodesic=False,
    )


# Mask clouds and convert to surface reflectance.
def mask_and_scale_landsat(image: ee.Image) -> ee.Image:
    """Apply Collection 2 masks and convert the RGB bands to reflectance."""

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
    """Build the Landsat 8/9 collection intersecting the complete region."""

    end_exclusive = event.end + timedelta(days=1)
    filters = ee.Filter.And(
        ee.Filter.date(event.start.isoformat(), end_exclusive.isoformat()),
        ee.Filter.bounds(region),
        ee.Filter.eq("PROCESSING_LEVEL", "L2SP"),
    )
    landsat8 = ee.ImageCollection("LANDSAT/LC08/C02/T1_L2").filter(filters)
    landsat9 = ee.ImageCollection("LANDSAT/LC09/C02/T1_L2").filter(filters)
    return landsat8.merge(landsat9).map(mask_and_scale_landsat)


# Rewrite the downloaded file with a common format and report its coverage.
def normalize_download(download_path: Path, output_path: Path) -> dict[str, object]:
    """Normalize nodata, compression, band metadata, and raster overviews."""

    with rasterio.open(download_path) as source:
        data = source.read().astype(np.int16)
        profile = source.profile.copy()
    # Earth Engine can encode pixels outside the requested geometry with the
    # int16 minimum during reprojection, even after unmask(). Treat any value
    # below the valid clamped reflectance range as nodata before publication.
    invalid = np.any((data == NO_DATA_VALUE) | (data < -2000), axis=0)
    data[:, invalid] = NO_DATA_VALUE
    profile.update(
        driver="GTiff",
        dtype="int16",
        count=3,
        nodata=NO_DATA_VALUE,
        compress="DEFLATE",
        predictor=2,
        tiled=True,
        blockxsize=256,
        blockysize=256,
    )
    temporary_path = output_path.with_suffix(".tmp.tif")
    with rasterio.open(temporary_path, "w", **profile) as target:
        target.write(data)
        target.descriptions = ("red", "green", "blue")
        target.update_tags(
            processing_version=PROCESSING_VERSION,
            reflectance_scale=REFLECTANCE_SCALE,
        )
        overview_levels = [level for level in (2, 4, 8, 16) if level < min(target.shape)]
        if overview_levels:
            target.build_overviews(overview_levels, Resampling.average)
            target.update_tags(ns="rio_overview", resampling="average")
    temporary_path.replace(output_path)
    finite = ~invalid
    return {
        "width": profile["width"],
        "height": profile["height"],
        "crs": str(profile["crs"]),
        "finite_fraction": float(finite.mean()),
    }


# Metadata of a file that already exists.
def existing_metadata(output_path: Path) -> dict[str, object]:
    """Read validation metadata from an existing output."""

    with rasterio.open(output_path) as source:
        data = source.read(masked=True)
        valid = ~np.any(np.ma.getmaskarray(data), axis=0)
        return {
            "width": source.width,
            "height": source.height,
            "crs": str(source.crs),
            "finite_fraction": float(valid.mean()),
        }


# Composite, download and record one site.
def download_event(
    event: EventSpec,
    bounds: dict[str, float],
    overwrite: bool,
    output_root: Path,
) -> dict[str, object]:
    """Download, normalize, and document one full-region composite."""

    region = full_region(bounds)
    collection = event_collection(event, region)
    collection_count = int(collection.size().getInfo())
    if collection_count == 0:
        raise RuntimeError(f"No Landsat 8/9 scenes found for {event.site_id}.")

    output_path = event.output_path(output_root)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.exists() and not overwrite:
        metadata = existing_metadata(output_path)
        status = "existing"
    else:
        composite = collection.median().clip(region)
        stored = (
            composite.multiply(REFLECTANCE_SCALE)
            .round()
            .clamp(-2000, 16000)
            .unmask(NO_DATA_VALUE)
            .toInt16()
        )
        download_url = stored.getDownloadURL(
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
        f"finite={metadata['finite_fraction']:.3f}; "
        f"shape={metadata['width']}x{metadata['height']}; {output_path}",
        flush=True,
    )
    return {
        "site_id": event.site_id,
        "start": event.start.isoformat(),
        "end": event.end.isoformat(),
        "datasets": "LANDSAT/LC08/C02/T1_L2;LANDSAT/LC09/C02/T1_L2",
        "bands": "SR_B4;SR_B3;SR_B2",
        "qa_mask": "QA_PIXEL bits 0-5 clear; QA_RADSAT = 0",
        "surface_reflectance_transform": "0.0000275 * DN - 0.2",
        "composite": "pixel-wise annual median",
        "scene_count": collection_count,
        "min_lon": bounds["min_lon"],
        "min_lat": bounds["min_lat"],
        "max_lon": bounds["max_lon"],
        "max_lat": bounds["max_lat"],
        "utm_epsg": event.utm_epsg,
        "export_scale_m": EXPORT_SCALE_M,
        "stored_reflectance_scale": REFLECTANCE_SCALE,
        "nodata": NO_DATA_VALUE,
        "width": metadata["width"],
        "height": metadata["height"],
        "crs": metadata["crs"],
        "finite_fraction": metadata["finite_fraction"],
        "processing_version": PROCESSING_VERSION,
        "status": status,
        "output_path": str(output_path),
    }


# Process the requested sites and write the manifest.
def main() -> int:
    """Download the requested full-region composites and write the manifest."""

    args = parse_args()
    config = load_config(CONFIG_PATH)
    project = earth_engine_project(config, args.gee_project)
    ee.Initialize(project=project)
    selected_sites = set(args.sites or [event.site_id for event in EVENTS])
    events = tuple(event for event in EVENTS if event.site_id in selected_sites)
    site_bounds = load_site_bounds(SITE_PATH)
    missing = [event.site_id for event in events if event.site_id not in site_bounds]
    if missing:
        raise ValueError(f"Missing configured site bounds: {', '.join(missing)}")
    rows = [
        download_event(
            event,
            site_bounds[event.site_id],
            args.overwrite,
            args.output_root,
        )
        for event in events
    ]
    manifest_path = args.output_root / "landsat89_true_colour_full_manifest.csv"
    atomic_write_csv(rows, manifest_path, list(rows[0].keys()))
    print(f"Wrote: {manifest_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
