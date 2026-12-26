#!/usr/bin/env python3
"""
Script: 06_gapfill_fusion_inputs.py
Objective: Create raw masks and blockwise SG gap-filled rasters for fusion support and native 5 km SMADI inputs.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-22
Last updated: 2026-08-25
Inputs: Workflow configuration, site ID, series, date interval, target resolution, and raw or prepared rasters.
Outputs: SG-supported GeoTIFFs, raw-observation masks, and resolution-specific inventory CSV files.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/06_gapfill_fusion_inputs.py --site-id US-Mo3 --series modis_ndvi --start-date 2015-08-01 --end-date 2024-03-31 --target-resolution 0.05
Dependencies: numpy, numba, rasterio, pyyaml
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import date
from pathlib import Path
import sys
from typing import NamedTuple

import numpy as np
import rasterio

from fusion_common import (
    CenterWindow,
    GapFillResult,
    SeriesRecord,
    daily_center_windows,
    discover_landsat_records,
    discover_moderate_records,
    gapfill_center_raster,
    landsat_calendar_center_windows,
    landsat_center_windows,
    load_fusion_config,
)
from global_common import (
    GridSpec,
    atomic_write_csv,
    get_site,
    landsat_wrs_from_scene_id,
    target_landsat_wrs,
)


ROOT = Path(__file__).resolve().parent
CONFIG_PATH = ROOT / "workflow_config.yaml"
FUSION_MODERATE_PROCESSING_VERSION = "sg_gapfill_v1"
SMADI_MODERATE_PROCESSING_VERSION = "sg_gapfill_smadi_0p05_v1"
MODIS_LST_FUSION_PROCESSING_VERSION = (
    "sg_gapfill_mod21a1d_sg31_min5_0p001_v1"
)
MODIS_LST_SMADI_PROCESSING_VERSION = (
    "sg_gapfill_mod21a1d_sg31_min5_0p05_v1"
)
MODIS_NDVI_FUSION_PROCESSING_VERSION = (
    "sg_gapfill_mcd43a4_all_processed_sg31_min5_0p001_v3"
)
MODIS_NDVI_SMADI_PROCESSING_VERSION = (
    "sg_gapfill_mcd43a4_all_processed_sg31_min5_0p05_v3"
)
VIIRS_NDVI_FUSION_PROCESSING_VERSION = (
    "sg_gapfill_vnp43ia4_all_processed_0p001_v2"
)
VIIRS_NDVI_SMADI_PROCESSING_VERSION = (
    "sg_gapfill_vnp43ia4_all_processed_0p05_v2"
)
LANDSAT_PROCESSING_VERSION = "sg_gapfill_target_wrs_v2"
LANDSAT_NDVI_PROCESSING_VERSION = (
    "sg_gapfill_landsat_ndvi_sg3m_min3_target_wrs_v3"
)
LANDSAT_LST_PROCESSING_VERSION = (
    "sg_gapfill_landsat_lst_sg3m_min3_target_wrs_v1"
)
SUPPORTED_RESOLUTIONS = {
    0.001: "0p001",
    0.05: "0p05",
}


SERIES = {
    "modis_lst": {
        "kind": "daily",
        "value_range": (250.0, 350.0),
        "band_name": "LST_1KM",
        "min_valid": 5,
        "half_window": 8,
        "window_size": 17,
        "window_basis": "calendar_days",
    },
    "modis_ndvi": {
        "kind": "daily",
        "value_range": (-1.0, 1.0),
        "band_name": "MODIS_NDVI_NBAR",
        "min_valid": 5,
        "half_window": 8,
        "window_size": 17,
        "window_basis": "calendar_days",
    },
    "viirs_ndvi": {
        "kind": "daily",
        "value_range": (-1.0, 1.0),
        "band_name": "VIIRS_NDVI_NBAR",
        "min_valid": 5,
        "half_window": 8,
        "window_size": 17,
        "window_basis": "calendar_days",
    },
    "landsat_lst": {
        "kind": "landsat",
        "value_range": (250.0, 350.0),
        "band_name": "lst",
        "min_valid": 3,
        "half_window": 2,
        "window_size": 5,
        "window_basis": "acquisition_scenes",
    },
    "landsat_ndvi": {
        "kind": "landsat",
        "value_range": (-1.0, 1.0),
        "band_name": "ndvi",
        "min_valid": 3,
        "half_window": 2,
        "window_size": 5,
        "window_basis": "acquisition_scenes",
    },
}


INVENTORY_FIELDS = [
    "site_id",
    "series",
    "series_kind",
    "target_resolution",
    "date",
    "scene_id",
    "wrs_path",
    "wrs_row",
    "raw_path",
    "filled_path",
    "mask_path",
    "raw_valid_fraction",
    "filled_valid_fraction",
    "filled_pixels",
    "rejected_out_of_range_pixels",
    "total_pixels",
    "filled_fraction",
    "window_size",
    "half_window",
    "window_basis",
    "window_observation_count",
    "polynomial_order",
    "minimum_valid",
    "require_both_sides",
    "allow_edge_extrapolation",
    "value_min",
    "value_max",
    "observed_values_preserved",
    "status",
    "message",
    "processing_version",
]


class GapFillOutputPaths(NamedTuple):
    filled: Path
    mask: Path


@dataclass(frozen=True)
class GapFillPlanRow:
    record: SeriesRecord
    window: CenterWindow | None
    status: str


def gapfill_output_paths(
    output_root: Path,
    series: str,
    site_id: str,
    day: date,
    scene_id: str = "",
    target_resolution: float = 0.001,
) -> GapFillOutputPaths:
    """Build deterministic SG and raw-mask output paths."""
    try:
        resolution_token = SUPPORTED_RESOLUTIONS[float(target_resolution)]
    except KeyError as error:
        raise ValueError(
            f"Unsupported target resolution: {target_resolution}"
        ) from error
    if series.startswith("landsat_"):
        if target_resolution != 0.001:
            raise ValueError("Landsat gap filling requires 0.001 degrees.")
        variable = series.removeprefix("landsat_")
        directory = (
            output_root / "landsat" / variable / site_id / f"{day:%Y}"
        )
        if not scene_id:
            raise ValueError("Landsat output paths require a scene ID.")
        prefix = f"{variable}_{site_id}_{day.isoformat()}_{scene_id}"
    else:
        directory = (
            output_root / "moderate" / series / site_id / f"{day:%Y}"
        )
        prefix = f"{series}_{site_id}_{day:%Y%m%d}"
    return GapFillOutputPaths(
        filled=directory / f"{prefix}_sg_{resolution_token}.tif",
        mask=directory / f"{prefix}_raw_mask_{resolution_token}.tif",
    )


def _record_identity(record: SeriesRecord, series_kind: str):
    if series_kind == "daily":
        return record.date
    return record.date, record.scene_id


def plan_gapfill_rows(
    records: list[SeriesRecord],
    series_kind: str,
    start: date,
    end: date,
    half_window: int,
    window_basis: str | None = None,
    minimum_observations: int = 1,
) -> list[GapFillPlanRow]:
    """Classify requested centers as fillable, edge, or incomplete."""
    if start > end:
        raise ValueError("start must not follow end.")
    ordered = sorted(records, key=lambda item: (item.date, item.scene_id))
    if series_kind == "daily":
        if window_basis not in {None, "calendar_days"}:
            raise ValueError("Daily series require calendar-day windows.")
        windows = daily_center_windows(ordered, half_window)
    elif series_kind == "landsat":
        if window_basis in {None, "acquisition_scenes"}:
            windows = landsat_center_windows(ordered, half_window)
        elif window_basis == "calendar_days":
            windows = landsat_calendar_center_windows(
                ordered,
                half_window,
                minimum_observations,
            )
        else:
            raise ValueError(f"Unknown Landsat window basis: {window_basis}")
    else:
        raise ValueError(f"Unknown series kind: {series_kind}")
    window_by_identity = {
        _record_identity(window.center, series_kind): window
        for window in windows
    }
    positions = {
        _record_identity(record, series_kind): index
        for index, record in enumerate(ordered)
    }
    rows = []
    for record in ordered:
        if not start <= record.date <= end:
            continue
        identity = _record_identity(record, series_kind)
        window = window_by_identity.get(identity)
        if window is not None:
            status = "fillable"
        else:
            position = positions[identity]
            if (
                series_kind == "landsat"
                and window_basis == "calendar_days"
            ):
                is_edge = (
                    (record.date - ordered[0].date).days < half_window
                    or (ordered[-1].date - record.date).days < half_window
                )
            else:
                is_edge = (
                    position < half_window
                    or position >= len(ordered) - half_window
                )
            if is_edge:
                status = "edge_copied"
            else:
                status = "incomplete_window_copied"
        rows.append(
            GapFillPlanRow(
                record=record,
                window=window,
                status=status,
            )
        )
    return rows


def _discover_records(
    scratch_root: Path,
    series: str,
    site_id: str,
    wrs_path: int | None,
    wrs_row: int | None,
    target_resolution: float,
) -> list[SeriesRecord]:
    settings = SERIES[series]
    if settings["kind"] == "daily":
        root = scratch_root / "raw" / "gee" / series / site_id
        return discover_moderate_records(
            root,
            series,
            site_id,
            resolution=target_resolution,
            band_index=1,
        )
    variable = series.removeprefix("landsat_")
    root = (
        scratch_root
        / "prepared"
        / "landsat"
        / site_id
        / variable
        / "aligned"
    )
    if wrs_path is None or wrs_row is None:
        raise ValueError(f"Target WRS is required for {series}/{site_id}.")
    return discover_landsat_records(
        root,
        variable,
        site_id,
        wrs_path,
        wrs_row,
    )


def processing_version_for_series(
    series: str,
    target_resolution: float = 0.001,
) -> str:
    """Return the restart contract version for a fusion-support series."""
    if series == "landsat_lst":
        return LANDSAT_LST_PROCESSING_VERSION
    if series == "landsat_ndvi":
        return LANDSAT_NDVI_PROCESSING_VERSION
    if series.startswith("landsat_"):
        return LANDSAT_PROCESSING_VERSION
    if series == "modis_lst":
        if target_resolution == 0.05:
            return MODIS_LST_SMADI_PROCESSING_VERSION
        return MODIS_LST_FUSION_PROCESSING_VERSION
    if series == "modis_ndvi":
        if target_resolution == 0.05:
            return MODIS_NDVI_SMADI_PROCESSING_VERSION
        return MODIS_NDVI_FUSION_PROCESSING_VERSION
    if series == "viirs_ndvi":
        if target_resolution == 0.05:
            return VIIRS_NDVI_SMADI_PROCESSING_VERSION
        return VIIRS_NDVI_FUSION_PROCESSING_VERSION
    if target_resolution == 0.05:
        return SMADI_MODERATE_PROCESSING_VERSION
    return FUSION_MODERATE_PROCESSING_VERSION


def _valid_existing(
    paths: GapFillOutputPaths,
    site,
    band_name: str,
    processing_version: str,
    value_range: tuple[float, float],
    wrs_path: int | None,
    wrs_row: int | None,
    target_resolution: float,
) -> bool:
    """Validate restartable SG and mask outputs."""
    if not paths.filled.exists() or not paths.mask.exists():
        return False
    grid = GridSpec.for_site(site, target_resolution)
    try:
        with rasterio.open(paths.filled) as filled:
            if (
                filled.shape != grid.shape
                or filled.crs is None
                or filled.crs.to_epsg() != 4326
                or not filled.transform.almost_equals(
                    grid.transform,
                    precision=12,
                )
                or filled.count != 1
                or filled.dtypes[0] != "float32"
                or filled.descriptions != (band_name,)
            ):
                return False
            tags = filled.tags()
            if tags.get("processing_version") != processing_version:
                return False
            if wrs_path is not None and (
                tags.get("wrs_path") != f"{wrs_path:03d}"
                or tags.get("wrs_row") != f"{wrs_row:03d}"
            ):
                return False
            lower, upper = value_range
            for _, window in filled.block_windows(1):
                values = filled.read(1, window=window, masked=True)
                finite = np.asarray(values.compressed())
                finite = finite[np.isfinite(finite)]
                if (
                    finite.size
                    and (finite.min() < lower or finite.max() > upper)
                ):
                    return False
        with rasterio.open(paths.mask) as mask:
            values = mask.read(1)
            if (
                mask.shape != grid.shape
                or mask.crs is None
                or mask.crs.to_epsg() != 4326
                or not mask.transform.almost_equals(
                    grid.transform,
                    precision=12,
                )
                or mask.count != 1
                or mask.dtypes[0] != "uint8"
                or not np.isin(values, [0, 1]).all()
                or mask.tags().get("processing_version")
                != processing_version
            ):
                return False
    except (OSError, ValueError):
        return False
    return True


def _inventory_row(
    site_id: str,
    series: str,
    settings: dict,
    plan_row: GapFillPlanRow,
    paths: GapFillOutputPaths,
    result: GapFillResult,
    status: str,
    message: str,
    target_resolution: float,
    processing_version: str,
) -> dict[str, object]:
    if settings["kind"] == "landsat":
        wrs_path, wrs_row = landsat_wrs_from_scene_id(
            plan_row.record.scene_id
        )
        wrs_path_value = f"{wrs_path:03d}"
        wrs_row_value = f"{wrs_row:03d}"
    else:
        wrs_path_value = ""
        wrs_row_value = ""
    return {
        "site_id": site_id,
        "series": series,
        "series_kind": settings["kind"],
        "target_resolution": target_resolution,
        "date": plan_row.record.date.isoformat(),
        "scene_id": plan_row.record.scene_id,
        "wrs_path": wrs_path_value,
        "wrs_row": wrs_row_value,
        "raw_path": str(plan_row.record.path),
        "filled_path": str(paths.filled),
        "mask_path": str(paths.mask),
        "raw_valid_fraction": result.raw_valid_fraction,
        "filled_valid_fraction": result.filled_valid_fraction,
        "filled_pixels": result.filled_pixels,
        "rejected_out_of_range_pixels": (
            result.rejected_out_of_range_pixels
        ),
        "total_pixels": result.total_pixels,
        "filled_fraction": (
            result.filled_pixels / result.total_pixels
            if result.total_pixels
            else np.nan
        ),
        "window_size": settings["window_size"],
        "half_window": settings["half_window"],
        "window_basis": settings["window_basis"],
        "window_observation_count": (
            len(plan_row.window.records)
            if plan_row.window is not None
            else 1
        ),
        "polynomial_order": 2,
        "minimum_valid": settings["min_valid"],
        "require_both_sides": "true",
        "allow_edge_extrapolation": "false",
        "value_min": settings["value_range"][0],
        "value_max": settings["value_range"][1],
        "observed_values_preserved": "true",
        "status": status,
        "message": message,
        "processing_version": processing_version,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-id", required=True)
    parser.add_argument("--series", choices=sorted(SERIES), required=True)
    parser.add_argument("--start-date", type=date.fromisoformat, required=True)
    parser.add_argument("--end-date", type=date.fromisoformat, required=True)
    parser.add_argument("--block-size", type=int)
    parser.add_argument(
        "--target-resolution",
        type=float,
        choices=sorted(SUPPORTED_RESOLUTIONS),
        default=0.001,
    )
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.start_date > args.end_date:
        raise ValueError("--start-date must not follow --end-date.")
    if (
        args.target_resolution == 0.05
        and args.series.startswith("landsat_")
    ):
        raise ValueError(
            "--target-resolution 0.05 is only available for daily series."
        )
    config = load_fusion_config(CONFIG_PATH)
    full_config_path = CONFIG_PATH
    import yaml

    with full_config_path.open(encoding="utf-8") as handle:
        full_config = yaml.safe_load(handle)
    site = get_site(
        Path(full_config["paths"]["source_site_csv"]),
        args.site_id,
    )
    scratch_root = Path(full_config["paths"]["scratch_root"])
    settings = dict(SERIES[args.series])
    sg_config = config["sg"]
    if settings["kind"] == "daily":
        if args.series == "modis_lst":
            settings["half_window"] = int(
                sg_config["modis_lst_half_window_days"]
            )
            settings["window_size"] = int(
                sg_config["modis_lst_window_days"]
            )
            settings["min_valid"] = int(
                sg_config["modis_lst_min_valid"]
            )
        elif args.series == "modis_ndvi":
            settings["half_window"] = int(
                sg_config["modis_ndvi_half_window_days"]
            )
            settings["window_size"] = int(
                sg_config["modis_ndvi_window_days"]
            )
            settings["min_valid"] = int(
                sg_config["modis_ndvi_min_valid"]
            )
        else:
            settings["half_window"] = int(
                sg_config["daily_half_window_days"]
            )
            settings["window_size"] = int(
                sg_config["daily_window_days"]
            )
            settings["min_valid"] = int(sg_config["daily_min_valid"])
    else:
        if args.series == "landsat_lst":
            settings["half_window"] = int(
                sg_config["landsat_lst_half_window_days"]
            )
            settings["window_size"] = int(
                sg_config["landsat_lst_window_days"]
            )
            settings["min_valid"] = int(
                sg_config["landsat_lst_min_valid"]
            )
            settings["window_basis"] = "calendar_days"
        elif args.series == "landsat_ndvi":
            settings["half_window"] = int(
                sg_config["landsat_ndvi_half_window_days"]
            )
            settings["window_size"] = int(
                sg_config["landsat_ndvi_window_days"]
            )
            settings["min_valid"] = int(
                sg_config["landsat_ndvi_min_valid"]
            )
            settings["window_basis"] = "calendar_days"
        else:
            settings["half_window"] = int(
                sg_config["landsat_half_window_scenes"]
            )
            settings["window_size"] = int(
                sg_config["landsat_window_scenes"]
            )
            settings["min_valid"] = int(
                sg_config["landsat_min_valid"]
            )
    block_size = (
        args.block_size
        if args.block_size is not None
        else int(config["block_size"])
    )
    if block_size < 1:
        raise ValueError("--block-size must be positive.")
    if settings["kind"] == "landsat":
        wrs_path, wrs_row = target_landsat_wrs(
            full_config,
            args.site_id,
        )
    else:
        wrs_path, wrs_row = None, None
    processing_version = processing_version_for_series(
        args.series,
        args.target_resolution,
    )
    records = _discover_records(
        scratch_root,
        args.series,
        args.site_id,
        wrs_path,
        wrs_row,
        args.target_resolution,
    )
    if not records:
        raise FileNotFoundError(
            f"No source records found for {args.series}/{args.site_id}."
        )
    plan_rows = plan_gapfill_rows(
        records,
        settings["kind"],
        args.start_date,
        args.end_date,
        settings["half_window"],
        settings["window_basis"],
        settings["min_valid"],
    )
    output_directory = (
        "fusion_inputs"
        if args.target_resolution == 0.001
        else "smadi_inputs"
    )
    output_root = scratch_root / "prepared" / output_directory
    inventory = []
    failures = 0
    for plan_row in plan_rows:
        paths = gapfill_output_paths(
            output_root,
            args.series,
            args.site_id,
            plan_row.record.date,
            plan_row.record.scene_id,
            args.target_resolution,
        )
        if (
            not args.overwrite
            and _valid_existing(
                paths,
                site,
                settings["band_name"],
                processing_version,
                settings["value_range"],
                wrs_path,
                wrs_row,
                args.target_resolution,
            )
        ):
            with rasterio.open(paths.filled) as source:
                tags = source.tags()
            result = GapFillResult(
                output_path=paths.filled,
                mask_path=paths.mask,
                raw_valid_fraction=float(
                    tags["raw_valid_fraction"]
                ),
                filled_valid_fraction=float(
                    tags["filled_valid_fraction"]
                ),
                filled_pixels=int(tags["filled_pixels"]),
                total_pixels=GridSpec.for_site(
                    site,
                    args.target_resolution,
                ).width
                * GridSpec.for_site(
                    site,
                    args.target_resolution,
                ).height,
                rejected_out_of_range_pixels=int(
                    tags.get("rejected_out_of_range_pixels", 0)
                ),
            )
            inventory.append(
                _inventory_row(
                    args.site_id,
                    args.series,
                    settings,
                    plan_row,
                    paths,
                    result,
                    "skipped_valid",
                    "ok",
                    args.target_resolution,
                    processing_version,
                )
            )
            continue
        if plan_row.window is None:
            window_records = (plan_row.record,)
            offsets = np.asarray([0.0], dtype=np.float64)
            center_index = 0
        else:
            window_records = plan_row.window.records
            offsets = plan_row.window.offsets
            center_index = plan_row.window.center_index
        metadata = {
            "processing_version": processing_version,
            "series": args.series,
            "series_kind": settings["kind"],
            "center_date": plan_row.record.date.isoformat(),
            "scene_id": plan_row.record.scene_id,
            "window_size": settings["window_size"],
            "half_window": settings["half_window"],
            "window_basis": settings["window_basis"],
            "window_observation_count": len(window_records),
            "polynomial_order": 2,
            "minimum_valid": settings["min_valid"],
            "require_both_sides": "true",
            "allow_edge_extrapolation": "false",
            "plan_status": plan_row.status,
            "target_resolution": args.target_resolution,
        }
        if wrs_path is not None and wrs_row is not None:
            metadata.update(
                {
                    "wrs_path": f"{wrs_path:03d}",
                    "wrs_row": f"{wrs_row:03d}",
                }
            )
        try:
            result = gapfill_center_raster(
                records=window_records,
                offsets=offsets,
                center_index=center_index,
                output_path=paths.filled,
                mask_path=paths.mask,
                min_valid=settings["min_valid"],
                value_range=settings["value_range"],
                block_size=block_size,
                metadata=metadata,
                band_name=settings["band_name"],
            )
            valid = _valid_existing(
                paths,
                site,
                settings["band_name"],
                processing_version,
                settings["value_range"],
                wrs_path,
                wrs_row,
                args.target_resolution,
            )
            if not valid:
                raise RuntimeError("Gap-filled outputs failed validation.")
            status = (
                "gap_filled"
                if plan_row.status == "fillable"
                else plan_row.status
            )
            message = "ok"
        except Exception as error:
            failures += 1
            status = "failed"
            message = str(error)
            result = GapFillResult(
                output_path=paths.filled,
                mask_path=paths.mask,
                raw_valid_fraction=np.nan,
                filled_valid_fraction=np.nan,
                filled_pixels=0,
                total_pixels=0,
            )
        inventory.append(
            _inventory_row(
                args.site_id,
                args.series,
                settings,
                plan_row,
                paths,
                result,
                status,
                message,
                args.target_resolution,
                processing_version,
            )
        )
        print(
            f"{args.series} {args.site_id} "
            f"{plan_row.record.date}: {status} ({message})",
            flush=True,
        )
    inventory_name = (
        f"{args.series}_{args.site_id}_"
        f"{args.start_date:%Y%m%d}_{args.end_date:%Y%m%d}"
    )
    if args.target_resolution != 0.001:
        inventory_name += (
            f"_{SUPPORTED_RESOLUTIONS[args.target_resolution]}"
        )
    inventory_path = (
        scratch_root
        / "inventory"
        / (
            "gapfill"
            if args.target_resolution == 0.001
            else "smadi_inputs"
        )
        / f"{inventory_name}.csv"
    )
    atomic_write_csv(inventory, inventory_path, INVENTORY_FIELDS)
    print(f"Wrote {inventory_path}; failed={failures}")
    return 1 if failures else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
