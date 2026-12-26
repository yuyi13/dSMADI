#!/usr/bin/env python3
"""
Script: step1.2_download_satellite_inputs.py
Objective: Download the Earth Engine rasters of one product and site, reproject the daily products in two steps, and validate every file.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: workflow_config.yaml, the paths file, the site table, and an Earth Engine login.
Outputs: <scratch_root>/raw/gee/<product>/<site>/ and <scratch_root>/inventory/raw/.
Usage: python pipeline/global/step1.2_download_satellite_inputs.py --product modis_ndvi --site-id US-Mo3 [--year 2023]
Dependencies: earthengine-api, numpy, pyproj, pyyaml, rasterio, requests
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import date, datetime, timedelta, timezone
import math
import os
from pathlib import Path
import shutil
import sys
from typing import NamedTuple

import numpy as np
from pyproj import CRS, Transformer
import rasterio
from rasterio.merge import merge as merge_rasters
from rasterio.transform import Affine
from rasterio.warp import Resampling, reproject, transform_bounds

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "functions"))

from gee_products import (  # noqa: E402
    build_daily_image,
    build_landsat_collection,
    intermediate_parameters,
    product_spec,
    select_smap_image,
)
from global_common import (  # noqa: E402
    GridSpec,
    Site,
    atomic_write_csv,
    block_label,
    earth_engine_project,
    get_site,
    load_config,
    requested_blocks,
    stream_download,
    target_landsat_wrs,
    validate_raster,
)


CONFIG_PATH = ROOT / "workflow_config.yaml"
INVENTORY_FIELDS = [
    "site_id",
    "product",
    "date",
    "scene_id",
    "wrs_path",
    "wrs_row",
    "time_utc",
    "spacecraft",
    "intermediate_path",
    "moderate_path",
    "fusion_path",
    "native_path",
    "status",
    "message",
    "valid_fraction",
    "processing_version",
]


class ModerateOutputPaths(NamedTuple):
    intermediate: Path
    moderate: Path
    fusion: Path | None


class ProjectedGrid(NamedTuple):
    crs: str
    width: int
    height: int
    transform: Affine


class TileWindow(NamedTuple):
    col_off: int
    row_off: int
    width: int
    height: int


def resolution_tag(resolution: float) -> str:
    """Convert a degree resolution into the project filename tag."""
    mapping = {
        0.001: "0p001",
        0.005: "0p005",
        0.01: "0p01",
        0.05: "0p05",
        0.1: "0p1",
    }
    try:
        return mapping[resolution]
    except KeyError as error:
        raise ValueError(f"Unsupported resolution tag: {resolution}") from error


def moderate_output_paths(
    output_root: Path,
    product: str,
    site: Site,
    day: date,
) -> ModerateOutputPaths:
    """Build deterministic intermediate and target-grid product paths."""
    spec = product_spec(product)
    if spec.intermediate_resolution is None:
        raise ValueError(f"{product} is not a moderate-resolution product.")
    directory = output_root / product / site.site_id / f"{day:%Y}"
    prefix = f"{product}_{site.site_id}_{day:%Y%m%d}"
    return ModerateOutputPaths(
        intermediate=directory / (
            f"{prefix}_intermediate_"
            f"{resolution_tag(spec.intermediate_resolution)}.tif"
        ),
        moderate=directory / f"{prefix}_0p05.tif",
        fusion=directory / f"{prefix}_0p001.tif",
    )


def landsat_native_grid(site: Site) -> ProjectedGrid:
    """Create a 30 m UTM grid covering the exact geographic site bounds."""
    zone = int(math.floor((site.lon + 180.0) / 6.0) + 1)
    epsg = 32600 + zone if site.lat >= 0 else 32700 + zone
    target_crs = CRS.from_epsg(epsg)
    left, bottom, right, top = transform_bounds(
        "EPSG:4326",
        target_crs,
        *site.bounds,
        densify_pts=21,
    )
    left = math.floor(left / 30.0) * 30.0
    bottom = math.floor(bottom / 30.0) * 30.0
    right = math.ceil(right / 30.0) * 30.0
    top = math.ceil(top / 30.0) * 30.0
    width = round((right - left) / 30.0)
    height = round((top - bottom) / 30.0)
    return ProjectedGrid(
        crs=target_crs.to_string(),
        width=width,
        height=height,
        transform=Affine(30.0, 0.0, left, 0.0, -30.0, top),
    )


def estimated_window_bytes(
    window: TileWindow,
    band_count: int,
    bytes_per_sample: int,
) -> int:
    """Estimate an uncompressed tile request size."""
    return (
        window.width
        * window.height
        * band_count
        * bytes_per_sample
    )


def tile_windows(
    grid: ProjectedGrid,
    band_count: int,
    bytes_per_sample: int,
    max_bytes: int,
    max_dimension: int,
) -> list[TileWindow]:
    """Split a projected grid into exact non-overlapping request windows."""
    bytes_per_pixel = band_count * bytes_per_sample
    max_pixels = max(1, max_bytes // bytes_per_pixel)
    edge = max(1, min(max_dimension, math.isqrt(max_pixels)))
    tile_width = min(grid.width, edge)
    tile_height = min(grid.height, edge)
    windows = []
    for row_off in range(0, grid.height, tile_height):
        height = min(tile_height, grid.height - row_off)
        for col_off in range(0, grid.width, tile_width):
            width = min(tile_width, grid.width - col_off)
            windows.append(
                TileWindow(
                    col_off=col_off,
                    row_off=row_off,
                    width=width,
                    height=height,
                )
            )
    return windows


def window_transform(
    grid: ProjectedGrid,
    window: TileWindow,
) -> Affine:
    """Return the affine transform for one grid window."""
    return grid.transform * Affine.translation(
        window.col_off,
        window.row_off,
    )


def _resampling(name: str) -> Resampling:
    try:
        return {
            "nearest": Resampling.nearest,
            "bilinear": Resampling.bilinear,
        }[name]
    except KeyError as error:
        raise ValueError(f"Unsupported resampling method: {name}") from error


def resample_intermediate(
    source_path: Path,
    output_path: Path,
    target_grid: GridSpec,
    band_names: list[str],
    resampling_by_band: dict[str, str],
    processing_version: str,
    metadata: dict[str, object],
) -> None:
    """Resample an EPSG:4326 intermediate onto one target grid."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(source_path) as source:
        if source.count != len(band_names):
            raise ValueError(
                f"Intermediate has {source.count} bands; "
                f"expected {len(band_names)}."
            )
        profile = source.profile.copy()
        profile.update(
            driver="GTiff",
            width=target_grid.width,
            height=target_grid.height,
            count=len(band_names),
            dtype="float32",
            crs=target_grid.crs,
            transform=target_grid.transform,
            nodata=np.nan,
            compress="deflate",
            predictor=3,
            tiled=True,
            blockxsize=256,
            blockysize=256,
        )
        with rasterio.open(output_path, "w", **profile) as destination:
            for band_index, band_name in enumerate(band_names, start=1):
                reproject(
                    source=rasterio.band(source, band_index),
                    destination=rasterio.band(destination, band_index),
                    src_transform=source.transform,
                    src_crs=source.crs,
                    src_nodata=source.nodata,
                    dst_transform=target_grid.transform,
                    dst_crs=target_grid.crs,
                    dst_nodata=np.nan,
                    resampling=_resampling(resampling_by_band[band_name]),
                    init_dest_nodata=True,
                )
                destination.set_band_description(band_index, band_name)
            destination.update_tags(
                processing_version=processing_version,
                **{
                    f"resampling_{band_name}": method
                    for band_name, method in resampling_by_band.items()
                },
                **{key: str(value) for key, value in metadata.items()},
            )


def valid_fraction(path: Path, band_index: int = 1) -> float:
    """Return the finite-pixel fraction for one raster band."""
    with rasterio.open(path) as dataset:
        values = dataset.read(band_index, masked=True)
    return float(np.count_nonzero(np.isfinite(values.filled(np.nan)))) / (
        values.shape[0] * values.shape[1]
    )


def _normalize_intermediate(
    path: Path,
    grid: GridSpec,
    band_names: list[str],
    metadata: dict[str, object],
) -> None:
    """Normalize an Earth Engine intermediate to float32 and exact metadata."""
    temporary = path.with_suffix(".normalized.tif")
    with rasterio.open(path) as source:
        if source.count != len(band_names):
            raise ValueError(
                f"Intermediate has {source.count} bands; "
                f"expected {len(band_names)}."
            )
        if source.width != grid.width or source.height != grid.height:
            raise ValueError(
                f"Intermediate shape {source.width}x{source.height} "
                f"does not match {grid.width}x{grid.height}."
            )
        profile = source.profile.copy()
        profile.update(
            driver="GTiff",
            count=len(band_names),
            dtype="float32",
            crs=grid.crs,
            transform=grid.transform,
            nodata=np.nan,
            compress="deflate",
            predictor=3,
        )
        with rasterio.open(temporary, "w", **profile) as destination:
            for band_index, band_name in enumerate(band_names, start=1):
                values = source.read(band_index).astype(np.float32)
                if source.nodata is not None:
                    values[values == source.nodata] = np.nan
                destination.write(values, band_index)
                destination.set_band_description(band_index, band_name)
            destination.update_tags(
                **{key: str(value) for key, value in metadata.items()}
            )
    os.replace(temporary, path)


def _source_exists(product: str, day: date, site: Site) -> bool:
    """Check whether one moderate source contains an image for a date."""
    import ee

    if product == "smap":
        target = datetime.combine(
            day,
            datetime.min.time(),
            tzinfo=timezone.utc,
        ) + timedelta(hours=10 - site.lon / 15.0)
        collection = ee.ImageCollection(
            product_spec(product).collection
        ).filterDate(
            (target - timedelta(hours=4)).isoformat(),
            (target + timedelta(hours=4)).isoformat(),
        )
    else:
        collection = ee.ImageCollection(
            product_spec(product).collection
        ).filterDate(
            day.isoformat(),
            (day + timedelta(days=1)).isoformat(),
        )
    return collection.size().getInfo() > 0


def _moderate_processing_version(product: str, target: str) -> str:
    return f"{product_spec(product).processing_version}_to_{target}_v1"


def _reusable_intermediate(path: Path, grid: GridSpec, product: str) -> bool:
    """Check whether a stored intermediate can serve a target grid without a new download."""
    spec = product_spec(product)
    return validate_raster(
        path,
        grid,
        list(spec.output_bands),
        "float32",
        spec.processing_version,
        spec.value_range,
    )[0]


def download_moderate_day(
    product: str,
    site: Site,
    day: date,
    output_root: Path,
    retries: int,
    overwrite: bool,
    with_fusion_grid: bool = True,
) -> dict[str, object]:
    """Download one moderate product date and produce its target grids.

    The 5 km index reads the 0.05 degree grid only. The 0.001 degree grid serves the fusion
    and the 100 m index; a later run builds it from the stored intermediate.
    """
    spec = product_spec(product)
    paths = moderate_output_paths(output_root, product, site, day)
    intermediate_grid = GridSpec.for_site(
        site,
        spec.intermediate_resolution,
    )
    targets = [("moderate", paths.moderate, 0.05, "0p05")]
    if with_fusion_grid:
        targets.append(("fusion", paths.fusion, 0.001, "0p001"))
    else:
        paths = paths._replace(fusion=None)
    processing_version = _moderate_processing_version(product, targets[-1][3])

    def target_state(path: Path, resolution: float, tag: str) -> tuple[bool, str]:
        return validate_raster(
            path,
            GridSpec.for_site(site, resolution),
            list(spec.output_bands),
            "float32",
            _moderate_processing_version(product, tag),
            spec.value_range,
        )

    if not overwrite and all(
        target_state(path, resolution, tag)[0]
        for _, path, resolution, tag in targets
    ):
        return _inventory_row(
            site,
            product,
            day,
            paths,
            status="skipped_valid",
            message="ok",
            fraction=valid_fraction(paths.moderate),
            processing_version=processing_version,
        )
    paths.intermediate.parent.mkdir(parents=True, exist_ok=True)
    temporary_intermediate = paths.intermediate.with_suffix(".part.tif")
    temporary_targets = [path.with_suffix(".part.tif") for _, path, _, _ in targets]
    for path in (temporary_intermediate, *temporary_targets):
        path.unlink(missing_ok=True)
    try:
        if overwrite or not _reusable_intermediate(
            paths.intermediate,
            intermediate_grid,
            product,
        ):
            if not _source_exists(product, day, site):
                return _inventory_row(
                    site,
                    product,
                    day,
                    paths,
                    status="missing_source",
                    message="no Earth Engine image",
                    fraction=np.nan,
                    processing_version=processing_version,
                )
            selected_time = ""
            time_difference = ""
            if product == "smap":
                image, selected, difference = select_smap_image(day, site)
                selected_time = selected.isoformat()
                time_difference = difference
            else:
                image = build_daily_image(product, day, site)
            url = image.getDownloadURL(
                intermediate_parameters(product, site, day)
            )
            stream_download(url, temporary_intermediate, retries=retries)
            _normalize_intermediate(
                temporary_intermediate,
                intermediate_grid,
                list(spec.output_bands),
                {
                    "processing_version": spec.processing_version,
                    "source_collection": spec.collection,
                    "source_date": day.isoformat(),
                    "intermediate_crs": intermediate_grid.crs,
                    "intermediate_resolution": spec.intermediate_resolution,
                    "selected_time_utc": selected_time,
                    "local_solar_time_difference_hours": time_difference,
                },
            )
            os.replace(temporary_intermediate, paths.intermediate)
        with rasterio.open(paths.intermediate) as dataset:
            source_tags = dataset.tags()
        for (target, path, resolution, tag), temporary in zip(
            targets,
            temporary_targets,
            strict=True,
        ):
            resample_intermediate(
                paths.intermediate,
                temporary,
                GridSpec.for_site(site, resolution),
                list(spec.output_bands),
                {
                    band: spec.resampling_for(target, band)
                    for band in spec.output_bands
                },
                _moderate_processing_version(product, tag),
                {
                    "source_collection": spec.collection,
                    "source_date": day.isoformat(),
                    "intermediate_crs": intermediate_grid.crs,
                    "intermediate_resolution": spec.intermediate_resolution,
                    "target_crs": "EPSG:4326",
                    "selected_time_utc": source_tags.get("selected_time_utc", ""),
                    "local_solar_time_difference_hours": source_tags.get(
                        "local_solar_time_difference_hours",
                        "",
                    ),
                    "target_resolution": resolution,
                },
            )
            valid, reason = target_state(temporary, resolution, tag)
            if not valid:
                raise RuntimeError(reason)
        for (_, path, _, _), temporary in zip(targets, temporary_targets, strict=True):
            os.replace(temporary, path)
        return _inventory_row(
            site,
            product,
            day,
            paths,
            status="downloaded",
            message="ok",
            fraction=valid_fraction(paths.moderate),
            processing_version=processing_version,
        )
    except Exception as error:
        return _inventory_row(
            site,
            product,
            day,
            paths,
            status="failed",
            message=str(error),
            fraction=np.nan,
            processing_version=processing_version,
        )
    finally:
        for path in (temporary_intermediate, *temporary_targets):
            path.unlink(missing_ok=True)


def _inventory_row(
    site: Site,
    product: str,
    day: date,
    paths: ModerateOutputPaths,
    status: str,
    message: str,
    fraction: float,
    processing_version: str,
) -> dict[str, object]:
    return {
        "site_id": site.site_id,
        "product": product,
        "date": day.isoformat(),
        "scene_id": "",
        "time_utc": "",
        "spacecraft": "",
        "intermediate_path": str(paths.intermediate),
        "moderate_path": str(paths.moderate),
        "fusion_path": "" if paths.fusion is None else str(paths.fusion),
        "native_path": "",
        "status": status,
        "message": message,
        "valid_fraction": fraction,
        "processing_version": processing_version,
    }


def _tile_download_parameters(
    grid: ProjectedGrid,
    window: TileWindow,
) -> dict[str, object]:
    transform = window_transform(grid, window)
    return {
        "crs": grid.crs,
        "crs_transform": list(transform)[:6],
        "dimensions": [window.width, window.height],
        "format": "GEO_TIFF",
        "filePerBand": False,
    }


def download_landsat_scene(
    image,
    site: Site,
    destination: Path,
    retries: int,
    max_bytes: int,
    max_dimension: int,
) -> None:
    """Download one masked Landsat scene through deterministic native tiles."""
    grid = landsat_native_grid(site)
    windows = tile_windows(
        grid,
        band_count=4,
        bytes_per_sample=4,
        max_bytes=max_bytes,
        max_dimension=max_dimension,
    )
    tile_root = destination.with_suffix(".tiles")
    shutil.rmtree(tile_root, ignore_errors=True)
    tile_root.mkdir(parents=True, exist_ok=True)
    tile_paths = []
    try:
        for index, window in enumerate(windows, start=1):
            tile_path = tile_root / f"tile_{index:04d}.tif"
            stream_download(
                image.getDownloadURL(
                    _tile_download_parameters(grid, window)
                ),
                tile_path,
                retries=retries,
            )
            tile_paths.append(tile_path)
        sources = [rasterio.open(path) for path in tile_paths]
        try:
            mosaic, transform = merge_rasters(sources)
            if mosaic.shape[1:] != (grid.height, grid.width):
                raise ValueError(
                    f"Landsat mosaic shape is {mosaic.shape[2]}x"
                    f"{mosaic.shape[1]}; expected {grid.width}x{grid.height}."
                )
            profile = sources[0].profile.copy()
            profile.update(
                width=grid.width,
                height=grid.height,
                count=4,
                dtype="float32",
                crs=grid.crs,
                transform=transform,
                nodata=np.nan,
                compress="deflate",
                predictor=3,
            )
            with rasterio.open(destination, "w", **profile) as output:
                output.write(mosaic.astype(np.float32))
                for band_index, band_name in enumerate(
                    product_spec("landsat").output_bands,
                    start=1,
                ):
                    output.set_band_description(band_index, band_name)
                output.update_tags(
                    processing_version=product_spec(
                        "landsat"
                    ).processing_version,
                    source_collection=(
                        "LANDSAT/LC08/C02/T1_L2+"
                        "LANDSAT/LC09/C02/T1_L2"
                    ),
                    target_resolution_m=30,
                )
        finally:
            for source in sources:
                source.close()
    finally:
        shutil.rmtree(tile_root, ignore_errors=True)


def download_landsat_range(
    site: Site,
    start: date,
    end: date,
    wrs_path: int,
    wrs_row: int,
    output_root: Path,
    retries: int,
    max_bytes: int,
    max_dimension: int,
    overwrite: bool,
) -> list[dict[str, object]]:
    """Download one target-WRS L2SP Landsat series for a site/date range."""
    collection = build_landsat_collection(
        start,
        end + timedelta(days=1),
        site,
        wrs_path,
        wrs_row,
    )
    size = collection.size().getInfo()
    images = collection.toList(size)
    rows = []
    native_dir = output_root / "landsat" / site.site_id
    native_dir.mkdir(parents=True, exist_ok=True)
    for index in range(size):
        image = images.get(index)
        import ee

        image = ee.Image(image)
        scene_id = image.get("system:index").getInfo()
        timestamp_ms = image.get("system:time_start").getInfo()
        observed = datetime.fromtimestamp(
            timestamp_ms / 1000.0,
            tz=timezone.utc,
        )
        spacecraft = image.get("SPACECRAFT_ID").getInfo()
        destination = native_dir / f"{scene_id}.tif"
        status = "downloaded"
        message = "ok"
        try:
            if destination.exists() and not overwrite:
                with rasterio.open(destination) as dataset:
                    version = dataset.tags().get("processing_version")
                    if (
                        dataset.count == 4
                        and version
                        == product_spec("landsat").processing_version
                    ):
                        status = "skipped_valid"
                    else:
                        destination.unlink()
            if status != "skipped_valid":
                temporary = destination.with_suffix(".part.tif")
                temporary.unlink(missing_ok=True)
                download_landsat_scene(
                    image,
                    site,
                    temporary,
                    retries,
                    max_bytes,
                    max_dimension,
                )
                os.replace(temporary, destination)
        except Exception as error:
            status = "failed"
            message = str(error)
            destination.with_suffix(".part.tif").unlink(missing_ok=True)
        print(f"landsat {site.site_id} {scene_id}: {status} ({message})", flush=True)
        rows.append(
            {
                "site_id": site.site_id,
                "product": "landsat",
                "date": observed.date().isoformat(),
                "scene_id": scene_id,
                "wrs_path": f"{wrs_path:03d}",
                "wrs_row": f"{wrs_row:03d}",
                "time_utc": observed.isoformat(),
                "spacecraft": spacecraft,
                "intermediate_path": "",
                "moderate_path": "",
                "fusion_path": "",
                "native_path": str(destination),
                "status": status,
                "message": message,
                "valid_fraction": (
                    valid_fraction(destination)
                    if destination.exists()
                    else np.nan
                ),
                "processing_version": product_spec(
                    "landsat"
                ).processing_version,
            }
        )
    return rows


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Download one Earth Engine product for one site. Without --year or dates "
        "the step covers the whole download period of workflow_config.yaml, year by year."
    )
    parser.add_argument(
        "--product",
        required=True,
        choices=["modis_lst", "modis_ndvi", "viirs_ndvi", "smap", "landsat"],
    )
    parser.add_argument("--site-id", required=True)
    parser.add_argument("--year", type=int)
    parser.add_argument("--start-date", type=date.fromisoformat)
    parser.add_argument("--end-date", type=date.fromisoformat)
    parser.add_argument("--max-days", type=int, help="stop after this number of days")
    parser.add_argument("--workers", type=int, help="days that are downloaded at the same time")
    parser.add_argument(
        "--without-fusion-grid",
        action="store_true",
        help="write no 0.001 degree grid, which only the 100 m index needs; a later run "
        "without this option adds it without a new download",
    )
    parser.add_argument("--gee-project")
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def download_daily_block(
    product: str,
    site: Site,
    days: list[date],
    output_root: Path,
    retries: int,
    overwrite: bool,
    with_fusion_grid: bool,
    workers: int,
) -> list[dict[str, object]]:
    """Download several days of one daily product at the same time, in the order of the dates."""

    def download(day: date) -> dict[str, object]:
        return download_moderate_day(
            product,
            site,
            day,
            output_root,
            retries,
            overwrite,
            with_fusion_grid,
        )

    rows = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for row in pool.map(download, days):
            rows.append(row)
            print(
                f"{product} {site.site_id} {row['date']}: {row['status']} ({row['message']})",
                flush=True,
            )
    return rows


def main() -> int:
    args = parse_args()
    if args.max_days is not None and args.max_days < 1:
        raise ValueError("--max-days must be positive.")
    config = load_config(CONFIG_PATH)
    earth_engine = config["earth_engine"]
    workers = int(earth_engine["workers"] if args.workers is None else args.workers)
    if workers < 1:
        raise ValueError("--workers must be positive.")
    project = earth_engine_project(config, args.gee_project)
    site = get_site(Path(config["paths"]["site_table"]), args.site_id)
    wrs = target_landsat_wrs(site) if args.product == "landsat" else None
    blocks = requested_blocks(args.year, args.start_date, args.end_date)
    output_root = Path(config["paths"]["scratch_root"]) / "raw" / "gee"
    inventory_root = Path(config["paths"]["scratch_root"]) / "inventory" / "raw"

    import ee

    ee.Initialize(project=project)
    # A block with failures does not stop the later ones; the step reports them at the end.
    failed = 0
    for start, end in blocks:
        if wrs is not None:
            rows = download_landsat_range(
                site=site,
                start=start,
                end=end,
                wrs_path=wrs[0],
                wrs_row=wrs[1],
                output_root=output_root,
                retries=int(earth_engine["retries"]),
                max_bytes=int(earth_engine["max_direct_bytes"] * earth_engine["safety_fraction"]),
                max_dimension=int(earth_engine["max_grid_dimension"]),
                overwrite=args.overwrite,
            )
            label = f"{start:%Y%m%d}_{end:%Y%m%d}"
        else:
            days = [
                start + timedelta(days=offset)
                for offset in range((end - start).days + 1)
            ][: args.max_days]
            rows = download_daily_block(
                args.product,
                site,
                days,
                output_root,
                int(earth_engine["retries"]),
                args.overwrite,
                not args.without_fusion_grid,
                workers,
            )
            label = block_label(days[0], days[-1])
        inventory_path = inventory_root / f"{args.product}_{site.site_id}_{label}.csv"
        atomic_write_csv(rows, inventory_path, INVENTORY_FIELDS)
        block_failed = sum(row["status"] == "failed" for row in rows)
        failed += block_failed
        print(f"wrote {inventory_path}; rows={len(rows)}, failed={block_failed}", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
