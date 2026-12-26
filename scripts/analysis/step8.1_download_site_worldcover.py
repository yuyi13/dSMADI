#!/usr/bin/env python3
"""
Script: step8.1_download_site_worldcover.py
Objective: Download ESA WorldCover 2021 land cover rasters within the bounds of the three northern-hemisphere sites.
Author: Yi Yu (with assistance from Claude)
Created: 2026-07-23
Last updated: 2026-12-25
Inputs: Google Earth Engine project ID and the site table of the global pipeline (pipeline/global/config/sites.csv).
Outputs: One GeoTIFF per site and a provenance manifest CSV in <store>/global_transferability/reference/esa_worldcover_2021.
Usage: python scripts/analysis/step8.1_download_site_worldcover.py --project <earth-engine-project> [--overwrite]
Dependencies: earthengine-api, requests, certifi
"""

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

from __future__ import annotations

import argparse
import csv
import time
from pathlib import Path
from typing import Any

import certifi
import ee
import requests


# Default paths and the dataset.
PROJECT_ROOT = Path("/g/data/ym05/agri_drought")
DEFAULT_SITE_PATH = (
    Path(__file__).resolve().parents[2]
    / "pipeline"
    / "global"
    / "config"
    / "sites.csv"
)
DEFAULT_OUTPUT_DIR = (
    PROJECT_ROOT
    / "global_transferability"
    / "reference"
    / "esa_worldcover_2021"
)
DATASET_ID = "ESA/WorldCover/v200"
BAND_NAME = "Map"
OUTPUT_CRS = "EPSG:4326"
OUTPUT_PIXEL_SIZE_DEGREES = 0.001
CATALOG_URL = (
    "https://developers.google.com/earth-engine/datasets/catalog/"
    "ESA_WorldCover_v200"
)


# Command-line options.
def parse_arguments() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Download 2021 ESA WorldCover rasters for site bounds defined in a CSV."
        )
    )
    parser.add_argument(
        "--project",
        required=True,
        help="Google Cloud project registered for Earth Engine.",
    )
    parser.add_argument(
        "--site-csv",
        type=Path,
        default=DEFAULT_SITE_PATH,
        help=f"Site CSV path (default: {DEFAULT_SITE_PATH}).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help=f"Output directory (default: {DEFAULT_OUTPUT_DIR}).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace existing site GeoTIFFs.",
    )
    return parser.parse_args()


# Read and check the site bounds.
def read_sites(site_path: Path) -> list[dict[str, Any]]:
    """Read and validate site identifiers, coordinates, and rectangular bounds."""
    required_columns = {
        "site_id",
        "site_name",
        "lat",
        "lon",
        "min_lon",
        "min_lat",
        "max_lon",
        "max_lat",
    }
    if not site_path.is_file():
        raise FileNotFoundError(f"Site CSV not found: {site_path}")

    with site_path.open(newline="", encoding="utf-8") as site_file:
        reader = csv.DictReader(site_file)
        missing_columns = required_columns.difference(reader.fieldnames or [])
        if missing_columns:
            raise ValueError(
                "Site CSV is missing column(s): "
                + ", ".join(sorted(missing_columns))
            )
        sites = list(reader)

    if not sites:
        raise ValueError("Site CSV contains no site records.")

    for site in sites:
        for column in (
            "lat",
            "lon",
            "min_lon",
            "min_lat",
            "max_lon",
            "max_lat",
        ):
            site[column] = float(site[column])
        if not (
            site["min_lon"] < site["lon"] < site["max_lon"]
            and site["min_lat"] < site["lat"] < site["max_lat"]
        ):
            raise ValueError(
                f"Exact location lies outside the bounds for {site['site_id']}."
            )

    return sites


# Number of pixels of a site at 0.001 degrees.
def pixel_dimensions(site: dict[str, Any]) -> tuple[int, int]:
    """Convert site bounds to exact output-grid dimensions."""
    width_float = (
        site["max_lon"] - site["min_lon"]
    ) / OUTPUT_PIXEL_SIZE_DEGREES
    height_float = (
        site["max_lat"] - site["min_lat"]
    ) / OUTPUT_PIXEL_SIZE_DEGREES
    width = round(width_float)
    height = round(height_float)

    if (
        abs(width - width_float) > 1e-6
        or abs(height - height_float) > 1e-6
    ):
        raise ValueError(
            f"Bounds for {site['site_id']} do not align to the "
            f"{OUTPUT_PIXEL_SIZE_DEGREES}° output grid."
        )
    return width, height


# Download one file.
def download_geotiff(url: str, output_path: Path) -> None:
    """Download one GeoTIFF securely and atomically."""
    part_path = output_path.with_suffix(output_path.suffix + ".part")
    for attempt in range(1, 4):
        try:
            with requests.get(
                url,
                stream=True,
                timeout=(30, 300),
                verify=certifi.where(),
            ) as response:
                response.raise_for_status()
                with part_path.open("wb") as output_file:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            output_file.write(chunk)
            break
        except requests.RequestException:
            if part_path.exists():
                part_path.unlink()
            if attempt == 3:
                raise
            time.sleep(2**attempt)

    with part_path.open("rb") as output_file:
        signature = output_file.read(4)
    if signature not in (b"II*\x00", b"MM\x00*"):
        part_path.unlink()
        raise ValueError(f"Earth Engine response is not a GeoTIFF: {output_path}")
    part_path.replace(output_path)


# Download every site and write the manifest.
def main() -> None:
    """Download all configured site rasters and write their provenance manifest."""
    args = parse_arguments()
    sites = read_sites(args.site_csv)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    ee.Initialize(project=args.project)
    collection = ee.ImageCollection(DATASET_ID)
    if collection.size().getInfo() != 1:
        raise RuntimeError(f"Expected one image in {DATASET_ID}.")

    source_image = collection.first()
    source_image_id = source_image.get("system:id").getInfo()
    map_image = source_image.select(BAND_NAME).unmask(0).toUint8()
    manifest_rows: list[dict[str, Any]] = []

    for site in sites:
        width, height = pixel_dimensions(site)
        output_path = args.output_dir / (
            f"worldcover_v200_2021_{site['site_id']}_0p001.tif"
        )
        status = "existing"

        if args.overwrite or not output_path.exists():
            region = ee.Geometry.Rectangle(
                [
                    site["min_lon"],
                    site["min_lat"],
                    site["max_lon"],
                    site["max_lat"],
                ],
                proj=OUTPUT_CRS,
                geodesic=False,
            )
            request = {
                "name": f"worldcover_v200_2021_{site['site_id']}_0p001",
                "bands": [BAND_NAME],
                "region": region,
                "crs": OUTPUT_CRS,
                "dimensions": [width, height],
                "filePerBand": False,
                "format": "GEO_TIFF",
            }
            print(f"Downloading {site['site_id']} to {output_path}")
            download_geotiff(map_image.clip(region).getDownloadURL(request), output_path)
            status = "downloaded"
        else:
            print(f"Keeping existing {output_path}")

        manifest_rows.append(
            {
                "site_id": site["site_id"],
                "site_name": site["site_name"],
                "source_dataset": DATASET_ID,
                "source_image": source_image_id,
                "source_band": BAND_NAME,
                "source_year": 2021,
                "source_native_resolution_m": 10,
                "source_pyramiding_policy": "MODE",
                "output_crs": OUTPUT_CRS,
                "output_pixel_size_degrees": OUTPUT_PIXEL_SIZE_DEGREES,
                "output_width": width,
                "output_height": height,
                "min_lon": site["min_lon"],
                "min_lat": site["min_lat"],
                "max_lon": site["max_lon"],
                "max_lat": site["max_lat"],
                "output_path": str(output_path),
                "status": status,
                "catalog_url": CATALOG_URL,
            }
        )

    manifest_path = args.output_dir / "worldcover_v200_2021_manifest.csv"
    with manifest_path.open("w", newline="", encoding="utf-8") as manifest_file:
        writer = csv.DictWriter(
            manifest_file,
            fieldnames=list(manifest_rows[0]),
        )
        writer.writeheader()
        writer.writerows(manifest_rows)
    print(f"Wrote provenance manifest: {manifest_path}")


if __name__ == "__main__":
    main()
