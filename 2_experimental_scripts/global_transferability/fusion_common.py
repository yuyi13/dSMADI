#!/usr/bin/env python3
"""
Script: fusion_common.py
Objective: Provide shared SG gap-filling, raster-series, pairing, caching, provenance, and fusion helpers.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-22
Last updated: 2026-08-25
Inputs: Workflow YAML, temporal raster records, masks, model manifests, and local ubESTARFM source.
Outputs: Validated fusion configuration, temporal products, cache metadata, and fused raster helpers.
Usage: Import from 06_gapfill_fusion_inputs.py and 07_fuse.py.
Dependencies: numpy, numba, rasterio, pyyaml
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import date, datetime, timedelta
from contextlib import ExitStack
import hashlib
import importlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

import numba
import numpy as np
import rasterio
from rasterio.windows import Window
import yaml

from global_common import landsat_wrs_from_scene_id


def load_fusion_config(path: Path) -> dict:
    """Read and validate the fusion-specific workflow configuration."""
    with path.open(encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict):
        raise ValueError("Workflow configuration must be a mapping.")
    if not isinstance(config.get("fusion"), dict):
        raise ValueError("Workflow configuration lacks fusion settings.")
    if not isinstance(config.get("paths"), dict):
        raise ValueError("Workflow configuration lacks paths.")
    fusion = dict(config["fusion"])
    fusion["paths"] = dict(config["paths"])
    required_positive = (
        "window_radius",
        "patch_size",
        "workers",
        "target_batch_size",
        "block_size",
    )
    for name in required_positive:
        if int(fusion.get(name, 0)) < 1:
            raise ValueError(f"fusion.{name} must be positive.")
    if fusion.get("method") not in {"zero_bias", "baseline"}:
        raise ValueError("fusion.method must be zero_bias or baseline.")
    clear_fraction_min = float(fusion.get("clear_fraction_min", -1))
    if not 0 <= clear_fraction_min <= 1:
        raise ValueError(
            "fusion.clear_fraction_min must be between zero and one."
        )
    sg = fusion.get("sg")
    if not isinstance(sg, dict):
        raise ValueError("fusion.sg must be a mapping.")
    for name in (
        "polynomial_order",
        "daily_window_days",
        "daily_half_window_days",
        "daily_min_valid",
        "landsat_window_scenes",
        "landsat_half_window_scenes",
        "landsat_min_valid",
        "modis_lst_window_days",
        "modis_lst_half_window_days",
        "modis_lst_min_valid",
        "modis_ndvi_window_days",
        "modis_ndvi_half_window_days",
        "modis_ndvi_min_valid",
        "landsat_lst_window_days",
        "landsat_lst_half_window_days",
        "landsat_lst_min_valid",
        "landsat_ndvi_window_days",
        "landsat_ndvi_half_window_days",
        "landsat_ndvi_min_valid",
    ):
        if int(sg.get(name, 0)) < 1:
            raise ValueError(f"fusion.sg.{name} must be positive.")
    if int(sg["polynomial_order"]) != 2:
        raise ValueError("Only quadratic SG fitting is supported.")
    if int(sg["daily_window_days"]) != (
        2 * int(sg["daily_half_window_days"]) + 1
    ):
        raise ValueError("Daily SG window and half-window are inconsistent.")
    if int(sg["landsat_window_scenes"]) != (
        2 * int(sg["landsat_half_window_scenes"]) + 1
    ):
        raise ValueError(
            "Landsat SG window and half-window are inconsistent."
        )
    if int(sg["modis_lst_window_days"]) != (
        2 * int(sg["modis_lst_half_window_days"]) + 1
    ):
        raise ValueError(
            "MODIS LST SG window and half-window are inconsistent."
        )
    if int(sg["landsat_lst_window_days"]) != (
        2 * int(sg["landsat_lst_half_window_days"]) + 1
    ):
        raise ValueError(
            "Landsat LST SG window and half-window are inconsistent."
        )
    if int(sg["modis_ndvi_window_days"]) != (
        2 * int(sg["modis_ndvi_half_window_days"]) + 1
    ):
        raise ValueError(
            "MODIS NDVI SG window and half-window are inconsistent."
        )
    if int(sg["landsat_ndvi_window_days"]) != (
        2 * int(sg["landsat_ndvi_half_window_days"]) + 1
    ):
        raise ValueError(
            "Landsat NDVI SG window and half-window are inconsistent."
        )
    if sg.get("require_both_sides") is not True:
        raise ValueError("SG fitting must require both temporal sides.")
    return fusion


def add_ubestarfm_to_path(config: dict) -> Path:
    """Put the reviewed local Python package source first on sys.path."""
    source = Path(config["paths"]["ubestarfm_python_src"]).resolve()
    if not source.is_dir():
        raise FileNotFoundError(
            f"ubESTARFM Python source is missing: {source}"
        )
    if str(source) not in sys.path:
        sys.path.insert(0, str(source))
    return source


def ubestarfm_identity(config: dict) -> dict[str, str]:
    """Return the runtime package version and exact local repository commit."""
    add_ubestarfm_to_path(config)
    module = importlib.import_module("ubestarfm")
    repo = Path(config["paths"]["ubestarfm_repo"]).resolve()
    commit = subprocess.run(
        ["git", "-C", str(repo), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    if len(commit) != 40:
        raise ValueError(f"Unexpected ubESTARFM commit identity: {commit}")
    return {
        "package": "ubestarfm",
        "version": module.__version__,
        "commit": commit,
        "repo": str(repo),
    }


@numba.njit(cache=True, parallel=True)
def _sg_fill_center_flat(
    values: np.ndarray,
    offsets: np.ndarray,
    center_index: int,
    min_valid: int,
    lower: float,
    upper: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit quadratic center estimates for flattened independent pixels."""
    pixel_count = values.shape[1]
    result = values[center_index].copy()
    filled = np.zeros(pixel_count, dtype=np.bool_)
    for pixel in numba.prange(pixel_count):
        if np.isfinite(result[pixel]):
            continue
        count = 0
        before = False
        after = False
        s0 = 0.0
        s1 = 0.0
        s2 = 0.0
        s3 = 0.0
        s4 = 0.0
        y0 = 0.0
        y1 = 0.0
        y2 = 0.0
        for index in range(values.shape[0]):
            value = values[index, pixel]
            if not np.isfinite(value):
                continue
            x = offsets[index]
            x2 = x * x
            count += 1
            before = before or index < center_index
            after = after or index > center_index
            s0 += 1.0
            s1 += x
            s2 += x2
            s3 += x2 * x
            s4 += x2 * x2
            y0 += value
            y1 += x * value
            y2 += x2 * value
        if count < min_valid or not before or not after:
            continue
        determinant = (
            s0 * (s2 * s4 - s3 * s3)
            - s1 * (s1 * s4 - s3 * s2)
            + s2 * (s1 * s3 - s2 * s2)
        )
        scale = max(1.0, abs(s0 * s2 * s4))
        if abs(determinant) <= np.finfo(np.float64).eps * scale:
            continue
        intercept_determinant = (
            y0 * (s2 * s4 - s3 * s3)
            - s1 * (y1 * s4 - s3 * y2)
            + s2 * (y1 * s3 - s2 * y2)
        )
        estimate = intercept_determinant / determinant
        if np.isfinite(estimate) and lower <= estimate <= upper:
            result[pixel] = estimate
            filled[pixel] = True
    return result, filled


def sg_fill_center(
    values: np.ndarray,
    offsets: np.ndarray,
    center_index: int,
    min_valid: int,
    value_range: tuple[float, float],
) -> tuple[np.ndarray, np.ndarray]:
    """Fill only missing center pixels with a supported quadratic estimate."""
    values = np.asarray(values, dtype=np.float64).copy()
    offsets = np.asarray(offsets, dtype=np.float64)
    if values.ndim != 3:
        raise ValueError("values must have shape (time, rows, cols).")
    if offsets.shape != (values.shape[0],):
        raise ValueError("offsets must match the time dimension.")
    if not np.isfinite(offsets).all():
        raise ValueError("offsets must be finite.")
    if not 0 <= center_index < values.shape[0]:
        raise ValueError("center_index is outside the time dimension.")
    if min_valid < 3:
        raise ValueError("Quadratic fitting requires at least three values.")
    lower, upper = (float(value) for value in value_range)
    if not np.isfinite([lower, upper]).all() or lower >= upper:
        raise ValueError("value_range must contain increasing finite bounds.")
    outside = np.isfinite(values) & (
        (values < lower) | (values > upper)
    )
    values[outside] = np.nan
    flat_result, flat_filled = _sg_fill_center_flat(
        np.ascontiguousarray(values.reshape(values.shape[0], -1)),
        np.ascontiguousarray(offsets),
        center_index,
        int(min_valid),
        lower,
        upper,
    )
    shape = values.shape[1:]
    return flat_result.reshape(shape), flat_filled.reshape(shape)


@dataclass(frozen=True)
class SeriesRecord:
    """One dated source raster in a fusion-support time series."""

    date: date
    path: Path
    scene_id: str
    band_index: int


@dataclass(frozen=True)
class CenterWindow:
    """A complete centered temporal window and its elapsed-day coordinates."""

    center: SeriesRecord
    records: tuple[SeriesRecord, ...]
    offsets: np.ndarray

    @property
    def center_index(self) -> int:
        """Return the centre's position in a fixed or variable window."""
        center_identity = (self.center.date, self.center.scene_id)
        for index, record in enumerate(self.records):
            if (record.date, record.scene_id) == center_identity:
                return index
        raise ValueError("Center record is absent from its temporal window.")


def daily_center_windows(
    records: list[SeriesRecord],
    half_window: int,
) -> list[CenterWindow]:
    """Return only complete centered windows over consecutive calendar days."""
    if half_window < 1:
        raise ValueError("half_window must be positive.")
    dates = [record.date for record in records]
    if len(dates) != len(set(dates)):
        raise ValueError("Daily series contains duplicate dates.")
    by_date = {record.date: record for record in records}
    windows = []
    for center in sorted(records, key=lambda item: item.date):
        expected_dates = [
            center.date + timedelta(days=offset)
            for offset in range(-half_window, half_window + 1)
        ]
        if not all(day in by_date for day in expected_dates):
            continue
        windows.append(
            CenterWindow(
                center=center,
                records=tuple(by_date[day] for day in expected_dates),
                offsets=np.arange(
                    -half_window,
                    half_window + 1,
                    dtype=np.float64,
                ),
            )
        )
    return windows


def landsat_center_windows(
    records: list[SeriesRecord],
    half_window: int,
) -> list[CenterWindow]:
    """Return complete acquisition-order windows with elapsed-day offsets."""
    if half_window < 1:
        raise ValueError("half_window must be positive.")
    identities = [(record.date, record.scene_id) for record in records]
    if len(identities) != len(set(identities)):
        raise ValueError("Landsat series contains duplicate scene identities.")
    dates = [record.date for record in records]
    if len(dates) != len(set(dates)):
        raise ValueError("Landsat series contains duplicate acquisition dates.")
    ordered = sorted(records, key=lambda item: (item.date, item.scene_id))
    windows = []
    for center_index in range(
        half_window,
        len(ordered) - half_window,
    ):
        selected = ordered[
            center_index - half_window:center_index + half_window + 1
        ]
        center = ordered[center_index]
        offsets = np.asarray(
            [(item.date - center.date).days for item in selected],
            dtype=np.float64,
        )
        windows.append(
            CenterWindow(
                center=center,
                records=tuple(selected),
                offsets=offsets,
            )
        )
    return windows


def landsat_calendar_center_windows(
    records: list[SeriesRecord],
    half_window_days: int,
    minimum_observations: int = 1,
) -> list[CenterWindow]:
    """Return complete centred Landsat calendar windows with variable scenes."""
    if half_window_days < 1:
        raise ValueError("half_window_days must be positive.")
    if minimum_observations < 1:
        raise ValueError("minimum_observations must be positive.")
    identities = [(record.date, record.scene_id) for record in records]
    if len(identities) != len(set(identities)):
        raise ValueError("Landsat series contains duplicate scene identities.")
    dates = [record.date for record in records]
    if len(dates) != len(set(dates)):
        raise ValueError("Landsat series contains duplicate acquisition dates.")
    ordered = sorted(records, key=lambda item: (item.date, item.scene_id))
    if not ordered:
        return []
    first_date = ordered[0].date
    last_date = ordered[-1].date
    windows = []
    for center in ordered:
        if (
            (center.date - first_date).days < half_window_days
            or (last_date - center.date).days < half_window_days
        ):
            continue
        selected = tuple(
            record
            for record in ordered
            if abs((record.date - center.date).days) <= half_window_days
        )
        if len(selected) < minimum_observations:
            continue
        offsets = np.asarray(
            [(record.date - center.date).days for record in selected],
            dtype=np.float64,
        )
        windows.append(
            CenterWindow(
                center=center,
                records=selected,
                offsets=offsets,
            )
        )
    return windows


def discover_moderate_records(
    root: Path,
    product: str,
    site_id: str,
    resolution: float = 0.001,
    band_index: int = 1,
) -> list[SeriesRecord]:
    """Discover dated daily moderate-product rasters at one target grid."""
    resolution_tokens = {
        0.001: "0p001",
        0.05: "0p05",
    }
    try:
        resolution_token = resolution_tokens[float(resolution)]
    except KeyError as error:
        raise ValueError(
            f"Unsupported moderate-product resolution: {resolution}"
        ) from error
    if band_index < 1:
        raise ValueError("band_index must be positive.")
    pattern = f"{product}_{site_id}_*_{resolution_token}.tif"
    expression = re.compile(
        rf"^{re.escape(product)}_{re.escape(site_id)}_"
        rf"(\d{{8}})_{resolution_token}\.tif$"
    )
    records = []
    for path in sorted(root.rglob(pattern)):
        match = expression.match(path.name)
        if match is None:
            continue
        records.append(
            SeriesRecord(
                date=datetime.strptime(
                    match.group(1),
                    "%Y%m%d",
                ).date(),
                path=path,
                scene_id="",
                band_index=band_index,
            )
        )
    dates = [record.date for record in records]
    if len(dates) != len(set(dates)):
        raise ValueError(f"Duplicate {product} dates for {site_id}.")
    return records


def discover_landsat_records(
    root: Path,
    variable: str,
    site_id: str,
    wrs_path: int,
    wrs_row: int,
) -> list[SeriesRecord]:
    """Discover an exact target-WRS aligned Landsat scene series."""
    pattern = f"{variable}_{site_id}_*_0p001.tif"
    expression = re.compile(
        rf"^{re.escape(variable)}_{re.escape(site_id)}_"
        r"(\d{4}-\d{2}-\d{2})_(.+)_0p001\.tif$"
    )
    records = []
    identities = set()
    for path in sorted(root.rglob(pattern)):
        match = expression.match(path.name)
        if match is None:
            continue
        scene_id = match.group(2)
        actual_wrs = landsat_wrs_from_scene_id(scene_id)
        if actual_wrs != (int(wrs_path), int(wrs_row)):
            raise ValueError(
                f"Unexpected Landsat WRS for {site_id}: {scene_id} is "
                f"{actual_wrs[0]:03d}/{actual_wrs[1]:03d}, expected "
                f"{int(wrs_path):03d}/{int(wrs_row):03d}."
            )
        identity = (date.fromisoformat(match.group(1)), scene_id)
        if identity in identities:
            raise ValueError(
                f"Duplicate Landsat scene {identity[1]} on {identity[0]}."
            )
        identities.add(identity)
        records.append(
            SeriesRecord(
                date=identity[0],
                path=path,
                scene_id=identity[1],
                band_index=1,
            )
        )
    return sorted(records, key=lambda item: (item.date, item.scene_id))


@dataclass(frozen=True)
class GapFillResult:
    """Summary and output paths for one center-raster operation."""

    output_path: Path
    mask_path: Path
    raw_valid_fraction: float
    filled_valid_fraction: float
    filled_pixels: int
    total_pixels: int
    rejected_out_of_range_pixels: int = 0


def spatial_windows(
    width: int,
    height: int,
    block_size: int,
):
    """Yield deterministic non-overlapping spatial processing windows."""
    if width < 1 or height < 1 or block_size < 1:
        raise ValueError("width, height, and block_size must be positive.")
    for row_off in range(0, height, block_size):
        for col_off in range(0, width, block_size):
            yield Window(
                col_off=col_off,
                row_off=row_off,
                width=min(block_size, width - col_off),
                height=min(block_size, height - row_off),
            )


def _tiled_profile_options(width: int, height: int) -> dict:
    """Return legal GeoTIFF tiling options for sufficiently large rasters."""
    if width < 16 or height < 16:
        return {}
    block_width = min(256, (width // 16) * 16)
    block_height = min(256, (height // 16) * 16)
    return {
        "tiled": True,
        "blockxsize": block_width,
        "blockysize": block_height,
    }


def gapfill_center_raster(
    records: list[SeriesRecord] | tuple[SeriesRecord, ...],
    offsets: np.ndarray,
    center_index: int,
    output_path: Path,
    mask_path: Path,
    min_valid: int,
    value_range: tuple[float, float],
    block_size: int,
    metadata: dict[str, object],
    band_name: str,
) -> GapFillResult:
    """Fill one center raster blockwise and preserve its raw observation mask."""
    records = list(records)
    if len(records) != len(offsets):
        raise ValueError("records and offsets must have equal lengths.")
    if not records:
        raise ValueError("records must not be empty.")
    if not 0 <= center_index < len(records):
        raise ValueError("center_index is outside records.")
    if not band_name:
        raise ValueError("band_name must not be empty.")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    mask_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_output = output_path.with_name(
        f".{output_path.name}.part"
    )
    temporary_mask = mask_path.with_name(f".{mask_path.name}.part")
    temporary_output.unlink(missing_ok=True)
    temporary_mask.unlink(missing_ok=True)

    raw_count = 0
    filled_count = 0
    total_pixels = 0
    rejected_out_of_range_count = 0
    lower, upper = (float(value) for value in value_range)
    with ExitStack() as stack:
        sources = [
            stack.enter_context(rasterio.open(record.path))
            for record in records
        ]
        template = sources[center_index]
        if template.dtypes[records[center_index].band_index - 1] != "float32":
            raise ValueError("Fusion-support source rasters must be float32.")
        for record, source in zip(records, sources, strict=True):
            if not 1 <= record.band_index <= source.count:
                raise ValueError(
                    f"Band {record.band_index} is absent from {record.path}."
                )
            if source.dtypes[record.band_index - 1] != "float32":
                raise ValueError(
                    f"Fusion-support source is not float32: {record.path}"
                )
            if (
                source.width != template.width
                or source.height != template.height
                or source.crs != template.crs
                or not source.transform.almost_equals(
                    template.transform,
                    precision=12,
                )
            ):
                raise ValueError(
                    f"Raster geometry does not match: {record.path}"
                )

        profile = template.profile.copy()
        profile.update(
            driver="GTiff",
            width=template.width,
            height=template.height,
            count=1,
            dtype="float32",
            nodata=np.nan,
            compress="deflate",
            predictor=3,
        )
        profile.update(
            _tiled_profile_options(template.width, template.height)
        )
        mask_profile = profile.copy()
        mask_profile.update(
            dtype="uint8",
            nodata=0,
            predictor=2,
        )
        destination = stack.enter_context(
            rasterio.open(temporary_output, "w", **profile)
        )
        mask_destination = stack.enter_context(
            rasterio.open(temporary_mask, "w", **mask_profile)
        )
        for window in spatial_windows(
            template.width,
            template.height,
            block_size,
        ):
            stack_values = []
            for record, source in zip(records, sources, strict=True):
                values = source.read(
                    record.band_index,
                    window=window,
                    masked=True,
                )
                stack_values.append(
                    values.filled(np.nan).astype(np.float64)
                )
            temporal_values = np.stack(stack_values)
            outside = np.isfinite(temporal_values) & (
                (temporal_values < lower) | (temporal_values > upper)
            )
            rejected_out_of_range_count += int(
                np.count_nonzero(outside)
            )
            temporal_values[outside] = np.nan
            center_original = temporal_values[center_index]
            raw_observed = np.isfinite(center_original)
            filled_values, newly_filled = sg_fill_center(
                temporal_values,
                offsets,
                center_index,
                min_valid,
                value_range,
            )
            output_values = filled_values.astype(np.float32)
            expected_observed = center_original.astype(np.float32)
            if not np.array_equal(
                output_values[raw_observed],
                expected_observed[raw_observed],
            ):
                raise RuntimeError("Observed center values were altered.")
            destination.write(output_values, 1, window=window)
            mask_destination.write(
                raw_observed.astype(np.uint8),
                1,
                window=window,
            )
            raw_count += int(np.count_nonzero(raw_observed))
            filled_count += int(np.count_nonzero(newly_filled))
            total_pixels += raw_observed.size
        destination.set_band_description(1, band_name)
        mask_destination.set_band_description(1, "raw_observed_mask")
        common_tags = {
            key: str(value)
            for key, value in metadata.items()
        }
        destination.update_tags(
            **common_tags,
            band_name=band_name,
            raw_mask_path=str(mask_path),
            raw_valid_fraction=raw_count / total_pixels,
            filled_valid_fraction=(
                raw_count + filled_count
            ) / total_pixels,
            filled_pixels=filled_count,
            rejected_out_of_range_pixels=rejected_out_of_range_count,
            observed_values_preserved="true",
        )
        mask_destination.update_tags(
            **common_tags,
            band_name="raw_observed_mask",
            raw_data_path=str(records[center_index].path),
            observed_values_preserved="true",
        )

    try:
        os.replace(temporary_output, output_path)
        os.replace(temporary_mask, mask_path)
    finally:
        temporary_output.unlink(missing_ok=True)
        temporary_mask.unlink(missing_ok=True)
    return GapFillResult(
        output_path=output_path,
        mask_path=mask_path,
        raw_valid_fraction=raw_count / total_pixels,
        filled_valid_fraction=(raw_count + filled_count) / total_pixels,
        filled_pixels=filled_count,
        total_pixels=total_pixels,
        rejected_out_of_range_pixels=rejected_out_of_range_count,
    )


def file_fingerprint(path: Path) -> dict[str, object]:
    """Return a content and filesystem fingerprint for one input file."""
    path = path.resolve()
    stat = path.stat()
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return {
        "path": str(path),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "sha256": digest.hexdigest(),
    }


def _raster_geometry(path: Path) -> dict[str, object] | None:
    """Return canonical geometry when a fingerprinted file is a raster."""
    try:
        with rasterio.open(path) as source:
            return {
                "width": source.width,
                "height": source.height,
                "transform": list(source.transform)[:6],
                "crs": source.crs.to_string() if source.crs else "",
            }
    except rasterio.errors.RasterioIOError:
        return None


def build_model_manifest(
    site_id: str,
    target: str,
    ndvi_source: str | None,
    reference_dates: tuple[str, str],
    scene_ids: tuple[str, str],
    training_paths: list[Path],
    mask_paths: list[Path],
    parameters: dict[str, object],
    identity: dict[str, str],
) -> dict[str, object]:
    """Build complete canonical model provenance and cache inputs."""
    if len(training_paths) != 4:
        raise ValueError("Exactly four training rasters are required.")
    if len(mask_paths) != 4:
        raise ValueError("Exactly four reference masks are required.")
    if len(reference_dates) != 2 or len(scene_ids) != 2:
        raise ValueError("Two reference dates and scene IDs are required.")
    fingerprints = [
        file_fingerprint(Path(path))
        for path in [*training_paths, *mask_paths]
    ]
    geometries = [
        geometry
        for geometry in (
            _raster_geometry(Path(path))
            for path in training_paths
        )
        if geometry is not None
    ]
    if geometries and any(
        geometry != geometries[0]
        for geometry in geometries[1:]
    ):
        raise ValueError("Training raster geometries do not match.")
    ubestarfm = {
        "package": identity.get("package", "ubestarfm"),
        "version": identity["version"],
        "commit": identity["commit"],
        "repo": identity["repo"],
    }
    return {
        "schema_version": 1,
        "site_id": site_id,
        "target": target,
        "ndvi_source": ndvi_source,
        "reference_dates": list(reference_dates),
        "scene_ids": list(scene_ids),
        "parameters": dict(parameters),
        "ubestarfm": ubestarfm,
        "training_roles": [
            "fine_1",
            "fine_2",
            "coarse_1",
            "coarse_2",
        ],
        "mask_roles": [
            "fine_mask_1",
            "fine_mask_2",
            "coarse_mask_1",
            "coarse_mask_2",
        ],
        "fingerprints": fingerprints,
        "geometry": geometries[0] if geometries else None,
    }


def _canonical_json(value: dict) -> str:
    return json.dumps(
        value,
        sort_keys=True,
        separators=(",", ":"),
    )


def cache_key(manifest: dict) -> str:
    """Build a stable short model key from canonical manifest content."""
    canonical = _canonical_json(manifest).encode()
    return hashlib.sha256(canonical).hexdigest()[:24]


def manifest_matches(stored: dict, expected: dict) -> bool:
    """Return whether two manifests describe exactly the same model."""
    return _canonical_json(stored) == _canonical_json(expected)


def atomic_write_json(value: dict, path: Path) -> None:
    """Write formatted JSON through atomic replacement."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp")
    temporary.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    os.replace(temporary, path)


def save_model_atomically(model, model_path: Path, save_model) -> None:
    """Save a maintained ubESTARFM model through atomic replacement."""
    model_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = model_path.with_name(
        f".{model_path.stem}.tmp{model_path.suffix}"
    )
    temporary.unlink(missing_ok=True)
    try:
        save_model(model, temporary)
        os.replace(temporary, model_path)
    finally:
        temporary.unlink(missing_ok=True)


@dataclass(frozen=True)
class ReferenceRecord:
    """One eligible fine/coarse reference identity and its support files."""

    date: date
    scene_id: str
    raw_fine_path: Path
    filled_fine_path: Path
    fine_mask_path: Path
    raw_coarse_path: Path
    filled_coarse_path: Path
    coarse_mask_path: Path
    raw_valid_fraction: float


@dataclass(frozen=True)
class ReferencePair:
    """Two adjacent eligible reference records."""

    first: ReferenceRecord
    second: ReferenceRecord


def select_reference_records(
    candidates: list[ReferenceRecord],
    minimum_fraction: float,
) -> list[ReferenceRecord]:
    """Select deterministic raw-clear references with complete support files."""
    if not 0 <= minimum_fraction <= 1:
        raise ValueError("minimum_fraction must be between zero and one.")
    identities = [(item.date, item.scene_id) for item in candidates]
    if len(identities) != len(set(identities)):
        raise ValueError("Reference candidates contain duplicate identities.")
    selected = []
    for candidate in sorted(
        candidates,
        key=lambda item: (item.date, item.scene_id),
    ):
        paths = (
            candidate.raw_fine_path,
            candidate.filled_fine_path,
            candidate.fine_mask_path,
            candidate.raw_coarse_path,
            candidate.filled_coarse_path,
            candidate.coarse_mask_path,
        )
        if (
            candidate.raw_valid_fraction >= minimum_fraction
            and all(Path(path).exists() for path in paths)
        ):
            selected.append(candidate)
    return selected


def assign_targets_to_pairs(
    references: list[ReferenceRecord],
    targets: list[date],
) -> dict[ReferencePair, list[date]]:
    """Assign target dates to non-overlapping adjacent half-open pairs."""
    ordered = sorted(
        references,
        key=lambda item: (item.date, item.scene_id),
    )
    unique_targets = sorted(set(targets))
    assignments: dict[ReferencePair, list[date]] = {}
    for first, second in zip(ordered[:-1], ordered[1:], strict=True):
        if first.date >= second.date:
            raise ValueError(
                "Adjacent reference dates must be strictly increasing."
            )
        pair = ReferencePair(first, second)
        assignments[pair] = [
            day
            for day in unique_targets
            if first.date <= day < second.date
        ]
    return assignments


def chunked(values: list, size: int):
    """Yield ordered list chunks with a positive maximum size."""
    if size < 1:
        raise ValueError("Chunk size must be positive.")
    for start in range(0, len(values), size):
        yield values[start:start + size]


def apply_raw_mask_and_range(
    prediction: np.ndarray,
    raw_mask: np.ndarray,
    value_range: tuple[float, float],
) -> np.ndarray:
    """Apply original target availability and physical output bounds."""
    prediction = np.asarray(prediction, dtype=np.float64)
    raw_mask = np.asarray(raw_mask)
    if prediction.shape != raw_mask.shape:
        raise ValueError("Prediction and raw mask shapes do not match.")
    lower, upper = (float(value) for value in value_range)
    if not np.isfinite([lower, upper]).all() or lower >= upper:
        raise ValueError("value_range must contain increasing finite bounds.")
    result = prediction.copy()
    invalid = (
        raw_mask != 1
    ) | ~np.isfinite(result) | (result < lower) | (result > upper)
    result[invalid] = np.nan
    return result
