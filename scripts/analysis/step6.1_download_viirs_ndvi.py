#!/usr/bin/env python3
"""
Script: step6.1_download_viirs_ndvi.py
Objective: Download VIIRS NDVI at 0.005 degrees for one tower tile and year and resample it onto the 0.001 degree MODIS grid.
Author: Yi Yu (with assistance from Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: Site index, year, Earth Engine project and the site table ancillary/study_sites.csv.
Outputs: Daily VIIRS NDVI GeoTIFFs and one inventory CSV file per site and year.
Usage: python scripts/analysis/step6.1_download_viirs_ndvi.py --site-index 12 --year 2023
Dependencies: earthengine-api, requests, rasterio, numpy
"""

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

import argparse
import csv
import os
import time
from datetime import date, timedelta
from pathlib import Path

import ee
import numpy as np
import rasterio
import requests
from rasterio.transform import Affine
from rasterio.warp import Resampling, reproject


# Period, collection, bands, grids and the default paths.
DOWNLOAD_START = date(2015, 8, 1)
DOWNLOAD_END = date(2024, 3, 31)
COLLECTION = "NASA/VIIRS/002/VNP43IA4"
RED_BAND = "Nadir_Reflectance_I1"
NIR_BAND = "Nadir_Reflectance_I2"
OUTPUT_BAND = "VNP43IA4_NDVI_NBAR"
PIXEL_SIZE = 0.001
GRID_SIZE = 1000
INTERMEDIATE_PIXEL_SIZE = 0.005
INTERMEDIATE_GRID_SIZE = 200
PROCESSING_VERSION = "wgs84_0p005_to_0p001_nearest_v1"
DEFAULT_SITE_CSV = Path(__file__).resolve().parents[2] / "ancillary" / "study_sites.csv"
DEFAULT_OUTPUT_ROOT = Path(
    "/scratch/os22/yy4778/agri_drought/2_viirs_ndvi_nbar"
)


# Days of one year within the download period.
def dates_for_year(year: int) -> list[date]:
    """Return dates in one year clipped to the approved archive period."""
    start = max(DOWNLOAD_START, date(year, 1, 1))
    end = min(DOWNLOAD_END, date(year, 12, 31))
    if start > end:
        return []
    return [
        start + timedelta(days=offset)
        for offset in range((end - start).days + 1)
    ]


# Row of the site table for a site index.
def read_site(site_csv: Path, site_index: int) -> dict[str, str]:
    """Read one 1-based site row from the authoritative project CSV."""
    with site_csv.open(newline="", encoding="utf-8") as handle:
        sites = list(csv.DictReader(handle))
    if site_index < 1 or site_index > len(sites):
        raise ValueError(
            f"site-index must be between 1 and {len(sites)}"
        )
    return sites[site_index - 1]


# Affine transform of the 0.001 degree grid of a tile.
def target_transform(site: dict[str, str]) -> Affine:
    """Build the exact 0.001-degree affine transform for a site."""
    return Affine(
        PIXEL_SIZE,
        0.0,
        float(site["xmn"]),
        0.0,
        -PIXEL_SIZE,
        float(site["ymx"]),
    )


# Affine transform of the 0.005 degree download grid.
def intermediate_transform(site: dict[str, str]) -> Affine:
    """Build the intermediate 0.005-degree WGS84 affine transform."""
    return Affine(
        INTERMEDIATE_PIXEL_SIZE,
        0.0,
        float(site["xmn"]),
        0.0,
        -INTERMEDIATE_PIXEL_SIZE,
        float(site["ymx"]),
    )


# File name of one day.
def output_path(
    output_root: Path,
    sitename: str,
    day: date,
) -> Path:
    """Build the dated VIIRS filename inside a site's directory."""
    return (
        output_root
        / sitename
        / f"VNP43IA4_NDVI_NBAR_{day:%Y%m%d}.tif"
    )


# Earth Engine request on the download grid.
def intermediate_download_parameters(
    site: dict[str, str],
    day: date,
) -> dict[str, object]:
    """Build Earth Engine parameters for only the 0.005-degree stage."""
    transform = intermediate_transform(site)
    return {
        "name": f"VNP43IA4_NDVI_NBAR_{day:%Y%m%d}",
        "crs": "EPSG:4326",
        "crs_transform": list(transform)[:6],
        "dimensions": [
            INTERMEDIATE_GRID_SIZE,
            INTERMEDIATE_GRID_SIZE,
        ],
        "format": "GEO_TIFF",
        "filePerBand": False,
    }


# Check the grid, type, processing version and values of a file.
def validate_raster(
    path: Path,
    site: dict[str, str],
) -> tuple[bool, str]:
    """Validate the downloaded raster against the approved MODIS grid."""
    if not path.exists():
        return False, "missing"

    try:
        with rasterio.open(path) as dataset:
            if dataset.count != 1:
                return False, f"band_count={dataset.count}"
            if (
                dataset.width != GRID_SIZE
                or dataset.height != GRID_SIZE
            ):
                return (
                    False,
                    f"shape={dataset.width}x{dataset.height}",
                )
            if dataset.crs is None or dataset.crs.to_epsg() != 4326:
                return False, f"crs={dataset.crs}"
            if dataset.dtypes[0] != "float32":
                return False, f"dtype={dataset.dtypes[0]}"
            if not dataset.transform.almost_equals(
                target_transform(site),
                precision=1.0e-12,
            ):
                return False, f"transform={dataset.transform}"
            processing_version = dataset.tags().get(
                "processing_version"
            )
            if processing_version != PROCESSING_VERSION:
                return (
                    False,
                    f"processing_version={processing_version}",
                )
    except Exception as error:
        return False, f"unreadable={error}"

    return True, "ok"


# Nearest-neighbour resampling onto the tile grid.
def resample_to_final(
    intermediate_path: Path,
    final_path: Path,
    site: dict[str, str],
) -> None:
    """Upsample a 0.005-degree WGS84 raster to 0.001 degrees."""
    with rasterio.open(intermediate_path) as source:
        if source.count != 1:
            raise ValueError(
                f"Intermediate band count is {source.count}; expected 1."
            )
        if (
            source.width != INTERMEDIATE_GRID_SIZE
            or source.height != INTERMEDIATE_GRID_SIZE
        ):
            raise ValueError(
                "Intermediate shape is "
                f"{source.width}x{source.height}; expected "
                f"{INTERMEDIATE_GRID_SIZE}x{INTERMEDIATE_GRID_SIZE}."
            )
        if source.crs is None or source.crs.to_epsg() != 4326:
            raise ValueError(
                f"Intermediate CRS is {source.crs}; expected EPSG:4326."
            )
        if not source.transform.almost_equals(
            intermediate_transform(site),
            precision=1.0e-12,
        ):
            raise ValueError(
                "Intermediate transform does not match the "
                "0.005-degree site grid."
            )

        profile = source.profile.copy()
        profile.update(
            driver="GTiff",
            width=GRID_SIZE,
            height=GRID_SIZE,
            count=1,
            dtype="float32",
            crs="EPSG:4326",
            transform=target_transform(site),
            nodata=np.nan,
            compress="deflate",
            predictor=3,
            tiled=True,
            blockxsize=256,
            blockysize=256,
        )
        with rasterio.open(final_path, "w", **profile) as destination:
            reproject(
                source=rasterio.band(source, 1),
                destination=rasterio.band(destination, 1),
                src_transform=source.transform,
                src_crs=source.crs,
                src_nodata=source.nodata,
                dst_transform=target_transform(site),
                dst_crs="EPSG:4326",
                dst_nodata=np.nan,
                resampling=Resampling.nearest,
                init_dest_nodata=True,
            )
            destination.set_band_description(1, OUTPUT_BAND)
            destination.update_tags(
                processing_version=PROCESSING_VERSION,
                reprojection_step_1=(
                    "VIIRS native sinusoidal to EPSG:4326 at 0.005 degree"
                ),
                reprojection_step_2=(
                    "EPSG:4326 0.005 degree to EPSG:4326 0.001 degree "
                    "using nearest neighbour"
                ),
            )


# NDVI image of one day.
def build_viirs_ndvi(
    day: date,
    site: dict[str, str],
) -> ee.Image:
    """Build one masked daily VIIRS NBAR NDVI image."""
    start = day.isoformat()
    end = (day + timedelta(days=1)).isoformat()
    region = ee.Geometry.Rectangle(
        [
            float(site["xmn"]),
            float(site["ymn"]),
            float(site["xmx"]),
            float(site["ymx"]),
        ],
        proj="EPSG:4326",
        geodesic=False,
    )
    image = ee.Image(
        ee.ImageCollection(COLLECTION)
        .filterDate(start, end)
        .filterBounds(region)
        .sort("system:time_start")
        .first()
    )
    red = image.select(RED_BAND)
    nir = image.select(NIR_BAND)
    denominator = nir.add(red)
    return (
        nir.subtract(red)
        .divide(denominator)
        .updateMask(red.mask().And(nir.mask()))
        .updateMask(denominator.gt(0))
        .rename(OUTPUT_BAND)
        .toFloat()
    )


# Download, resample and check one day, with repeated attempts.
def download_with_retry(
    url: str,
    destination: Path,
    max_retries: int = 5,
) -> None:
    """Stream an Earth Engine download with exponential-backoff retries."""
    for attempt in range(max_retries + 1):
        try:
            with requests.get(
                url,
                stream=True,
                timeout=300,
            ) as response:
                response.raise_for_status()
                with destination.open("wb") as handle:
                    for chunk in response.iter_content(
                        chunk_size=1024 * 1024
                    ):
                        if chunk:
                            handle.write(chunk)
            return
        except Exception:
            if attempt == max_retries:
                raise
            time.sleep(2 ** (attempt + 1))


# One row of the inventory.
def _inventory_row(
    day: date,
    site: dict[str, str],
    year: int,
    path: Path,
    status: str,
    message: str,
) -> dict[str, object]:
    """Build one consistently ordered inventory record."""
    return {
        "date": day.isoformat(),
        "sitename": site["sitename"],
        "siteid": site["siteid"],
        "year": year,
        "path": str(path),
        "status": status,
        "message": message,
    }


# Write the inventory.
def _write_inventory(
    rows: list[dict[str, object]],
    destination: Path,
) -> None:
    """Write one site-year inventory atomically."""
    temporary = destination.with_suffix(".csv.tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "date",
                "sitename",
                "siteid",
                "year",
                "path",
                "status",
                "message",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, destination)


# Download every day of a site and year in parallel.
def download_site_year(
    site_index: int,
    year: int,
    max_days: int | None,
    gee_project: str,
    site_csv: Path = DEFAULT_SITE_CSV,
    output_root: Path = DEFAULT_OUTPUT_ROOT,
) -> int:
    """Download and validate all requested dates for one site-year."""
    ee.Initialize(project=gee_project)
    site = read_site(site_csv, site_index)
    days = dates_for_year(year)
    if max_days is not None:
        days = days[:max_days]

    site_dir = output_root / site["sitename"]
    inventory_dir = output_root / "_inventory"
    site_dir.mkdir(parents=True, exist_ok=True)
    inventory_dir.mkdir(parents=True, exist_ok=True)
    inventory_path = (
        inventory_dir / f"{site['sitename']}_{year}.csv"
    )
    rows: list[dict[str, object]] = []

    for item_number, day in enumerate(days, start=1):
        final_path = output_path(
            output_root,
            site["sitename"],
            day,
        )
        valid, message = validate_raster(final_path, site)
        if valid:
            rows.append(
                _inventory_row(
                    day,
                    site,
                    year,
                    final_path,
                    "skipped_valid",
                    message,
                )
            )
            print(
                f"[{item_number}/{len(days)}] "
                f"{site['siteid']} {day}: skipped valid file",
                flush=True,
            )
            continue

        intermediate_path = Path(
            f"{final_path}.intermediate_0p005.tif"
        )
        temporary_path = Path(f"{final_path}.part.tif")
        intermediate_path.unlink(missing_ok=True)
        temporary_path.unlink(missing_ok=True)
        try:
            image = build_viirs_ndvi(day, site)
            parameters = intermediate_download_parameters(
                site,
                day,
            )
            download_with_retry(
                image.getDownloadURL(parameters),
                intermediate_path,
            )
            resample_to_final(
                intermediate_path,
                temporary_path,
                site,
            )
            valid, message = validate_raster(
                temporary_path,
                site,
            )
            if not valid:
                raise RuntimeError(message)
            os.replace(temporary_path, final_path)
            status = "downloaded"
        except Exception as error:
            status = "failed"
            message = str(error)
        finally:
            intermediate_path.unlink(missing_ok=True)
            temporary_path.unlink(missing_ok=True)

        rows.append(
            _inventory_row(
                day,
                site,
                year,
                final_path,
                status,
                message,
            )
        )
        print(
            f"[{item_number}/{len(days)}] "
            f"{site['siteid']} {day}: {status} ({message})",
            flush=True,
        )

    _write_inventory(rows, inventory_path)
    failed = sum(row["status"] == "failed" for row in rows)
    print(
        f"Completed {site['siteid']} {year}: "
        f"{len(rows) - failed} successful, {failed} failed",
        flush=True,
    )
    return 1 if failed else 0


# Command-line options.
def parse_args() -> argparse.Namespace:
    """Parse one site-year downloader invocation."""
    parser = argparse.ArgumentParser(
        description=(
            "Download daily VIIRS VNP43IA4 NDVI onto a project site grid."
        )
    )
    parser.add_argument("--site-index", type=int, required=True)
    parser.add_argument("--year", type=int, required=True)
    parser.add_argument("--max-days", type=int)
    parser.add_argument(
        "--gee-project",
        default="yiyu-research",
    )
    parser.add_argument(
        "--site-csv",
        type=Path,
        default=DEFAULT_SITE_CSV,
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
    )
    return parser.parse_args()


# Entry point.
def main() -> int:
    """Validate CLI arguments and run one site-year download."""
    args = parse_args()
    if args.year < 2015 or args.year > 2024:
        raise ValueError("year must be between 2015 and 2024")
    if args.max_days is not None and args.max_days < 1:
        raise ValueError("max-days must be positive")
    return download_site_year(
        site_index=args.site_index,
        year=args.year,
        max_days=args.max_days,
        gee_project=args.gee_project,
        site_csv=args.site_csv,
        output_root=args.output_root,
    )


if __name__ == "__main__":
    raise SystemExit(main())
