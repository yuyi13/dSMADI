#!/usr/bin/env python3
"""
Script: step4.1_fuse_lst_ndvi.py
Objective: Fuse the gap-filled Landsat and moderate-resolution LST or NDVI of one site with ubESTARFM.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-22
Last updated: 2026-12-25
Inputs: Gap-filled rasters, masks, and inventories of step 3.1, and a local ubESTARFM checkout.
Outputs: <scratch_root>/fused_gapfilled/, fused_masked/, fusion_models/, and inventory/fusion/.
Usage: python pipeline/global/step4.1_fuse_lst_ndvi.py --site-id US-Mo3 --target ndvi --ndvi-source modis [--year 2020] [--overwrite]
Dependencies: numba, numpy, pyyaml, rasterio, ubestarfm, git
"""

from __future__ import annotations

import argparse
import csv
from contextlib import ExitStack
from dataclasses import dataclass
from datetime import date
import json
import os
from pathlib import Path
import sys
from typing import Callable

import numpy as np
import rasterio
from rasterio.windows import Window

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "functions"))

from fusion_common import (  # noqa: E402
    ReferenceRecord,
    add_ubestarfm_to_path,
    apply_raw_mask_and_range,
    assign_targets_to_pairs,
    atomic_write_json,
    build_model_manifest,
    cache_key,
    chunked,
    load_fusion_config,
    manifest_matches,
    save_model_atomically,
    select_reference_records,
    ubestarfm_identity,
)
from global_common import (  # noqa: E402
    DOWNLOAD_END,
    DOWNLOAD_START,
    GridSpec,
    Site,
    atomic_write_csv,
    get_site,
    landsat_wrs_from_scene_id,
    load_config,
    requested_period,
    target_landsat_wrs,
)


CONFIG_PATH = ROOT / "workflow_config.yaml"
LST_PROCESSING_VERSION = (
    "python_ubestarfm_target_wrs_dual_lst_sg31_sg3m_v4"
)
NDVI_PROCESSING_VERSIONS = {
    "modis": "python_ubestarfm_modis_ndvi_sg31_sg3m_v4",
    "viirs": "python_ubestarfm_viirs_ndvi_sg17_sg3m_v4",
}
SUCCESSFUL_GAPFILL_STATUSES = {
    "gap_filled",
    "edge_copied",
    "incomplete_window_copied",
    "skipped_valid",
}
FUSION_INVENTORY_FIELDS = [
    "site_id",
    "target",
    "ndvi_source",
    "date",
    "coarse_series",
    "coarse_filled_path",
    "coarse_mask_path",
    "raw_valid_fraction",
    "output_path",
    "output_valid_fraction",
    "gapfilled_output_path",
    "gapfilled_valid_fraction",
    "masked_output_path",
    "masked_valid_fraction",
    "reference_date_1",
    "reference_date_2",
    "reference_scene_1",
    "reference_scene_2",
    "model_path",
    "manifest_path",
    "cache_key",
    "cache_status",
    "joint_valid_pixels",
    "joint_valid_fraction",
    "clear_fraction_min",
    "status",
    "message",
    "ubestarfm_version",
    "ubestarfm_commit",
    "processing_version",
]


@dataclass(frozen=True)
class FusionEngine:
    """Injected maintained ubESTARFM operations."""

    train: Callable
    predict_batch: Callable
    save_model: Callable
    load_model: Callable


@dataclass(frozen=True)
class InventoryRecord:
    """One successful gap-fill inventory record."""

    date: date
    scene_id: str
    raw_path: Path
    filled_path: Path
    mask_path: Path
    raw_valid_fraction: float


def processing_version_for_target(
    target: str,
    ndvi_source: str | None = None,
) -> str:
    """Return the target- and source-specific fusion contract."""
    validate_target_arguments(target, ndvi_source)
    if target == "lst":
        return LST_PROCESSING_VERSION
    return NDVI_PROCESSING_VERSIONS[str(ndvi_source)]


def validate_target_arguments(
    target: str,
    ndvi_source: str | None,
) -> None:
    """Validate the target-specific moderate-resolution source."""
    if target not in {"lst", "ndvi"}:
        raise ValueError(f"Unsupported fusion target: {target}")
    if target == "lst" and ndvi_source is not None:
        raise ValueError("--ndvi-source is not accepted for LST.")
    if target == "ndvi" and ndvi_source not in {"modis", "viirs"}:
        raise ValueError("NDVI requires --ndvi-source modis or viirs.")


def fusion_output_path(
    scratch_root: Path,
    target: str,
    ndvi_source: str | None,
    site_id: str,
    day: date,
    variant: str = "gapfilled",
) -> Path:
    """Build one stable variant-specific fusion output path."""
    validate_target_arguments(target, ndvi_source)
    if variant not in {"gapfilled", "masked"}:
        raise ValueError("Fusion variant must be gapfilled or masked.")
    product_root = f"fused_{variant}"
    if target == "lst":
        directory = (
            scratch_root / product_root / "lst" / site_id / f"{day:%Y}"
        )
        filename = (
            f"fused_{variant}_lst_{site_id}_{day:%Y%m%d}_0p001.tif"
        )
    else:
        directory = (
            scratch_root
            / product_root
            / "ndvi"
            / str(ndvi_source)
            / site_id
            / f"{day:%Y}"
        )
        filename = (
            f"fused_{variant}_ndvi_{ndvi_source}_{site_id}_"
            f"{day:%Y%m%d}_0p001.tif"
        )
    return directory / filename


def resolve_fusion_series(
    target: str,
    ndvi_source: str | None,
) -> tuple[str, str, tuple[float, float]]:
    """Resolve fine/coarse SG series and output physical bounds."""
    validate_target_arguments(target, ndvi_source)
    if target == "lst":
        return "landsat_lst", "modis_lst", (250.0, 350.0)
    coarse_series = (
        "modis_ndvi" if ndvi_source == "modis" else "viirs_ndvi"
    )
    return "landsat_ndvi", coarse_series, (-1.0, 1.0)


def require_full_gapfill(
    inventory_root: Path,
    series: str,
    site_id: str,
) -> None:
    """Require the gap-filled series of the whole download period.

    The reference pairs come from the gap-fill inventories, so an inventory of a part of the
    period would give other pairs.
    """
    path = inventory_root / (
        f"{series}_{site_id}_{DOWNLOAD_START:%Y%m%d}_{DOWNLOAD_END:%Y%m%d}.csv"
    )
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(
            f"Missing gap-fill inventory of the whole period: {path}. "
            f"Run step 3.1 with --site-id {site_id} --series {series} first."
        )


def read_gapfill_inventory(
    inventory_root: Path,
    series: str,
    site_id: str,
) -> list[InventoryRecord]:
    """Read and deduplicate successful gap-fill inventory records."""
    paths = sorted(inventory_root.glob(f"{series}_{site_id}_*.csv"))
    if not paths:
        raise FileNotFoundError(
            f"No gap-fill inventory found for {series}/{site_id}."
        )
    records: dict[tuple[date, str], InventoryRecord] = {}
    for path in paths:
        with path.open(newline="", encoding="utf-8-sig") as handle:
            for row in csv.DictReader(handle):
                if (
                    row.get("site_id") != site_id
                    or row.get("series") != series
                    or row.get("status") not in SUCCESSFUL_GAPFILL_STATUSES
                ):
                    continue
                record = InventoryRecord(
                    date=date.fromisoformat(row["date"]),
                    scene_id=row.get("scene_id", "").strip(),
                    raw_path=Path(row["raw_path"]),
                    filled_path=Path(row["filled_path"]),
                    mask_path=Path(row["mask_path"]),
                    raw_valid_fraction=float(row["raw_valid_fraction"]),
                )
                records[(record.date, record.scene_id)] = record
    if not records:
        raise RuntimeError(
            f"No successful gap-fill rows found for {series}/{site_id}."
        )
    return sorted(
        records.values(),
        key=lambda item: (item.date, item.scene_id),
    )


def build_reference_candidates(
    fine_records: list[InventoryRecord],
    coarse_records: list[InventoryRecord],
) -> list[ReferenceRecord]:
    """Join fine records to same-day coarse support, choosing one scene/day."""
    coarse_by_date: dict[date, InventoryRecord] = {}
    for record in coarse_records:
        if record.date in coarse_by_date:
            raise ValueError(
                f"Moderate inventory has duplicate date {record.date}."
            )
        coarse_by_date[record.date] = record
    best_fine_by_date: dict[date, InventoryRecord] = {}
    for record in fine_records:
        current = best_fine_by_date.get(record.date)
        if current is None or (
            record.raw_valid_fraction,
            record.scene_id,
        ) > (
            current.raw_valid_fraction,
            current.scene_id,
        ):
            best_fine_by_date[record.date] = record
    candidates = []
    for day, fine in sorted(best_fine_by_date.items()):
        coarse = coarse_by_date.get(day)
        if coarse is None:
            continue
        candidates.append(
            ReferenceRecord(
                date=day,
                scene_id=fine.scene_id,
                raw_fine_path=fine.raw_path,
                filled_fine_path=fine.filled_path,
                fine_mask_path=fine.mask_path,
                raw_coarse_path=coarse.raw_path,
                filled_coarse_path=coarse.filled_path,
                coarse_mask_path=coarse.mask_path,
                raw_valid_fraction=fine.raw_valid_fraction,
            )
        )
    return candidates


def validate_reference_wrs(
    records: list[InventoryRecord],
    expected_wrs: tuple[int, int],
    site_id: str,
) -> None:
    """Reject any fine-resolution reference outside the site lookup WRS."""
    for record in records:
        try:
            actual_wrs = landsat_wrs_from_scene_id(record.scene_id)
        except ValueError as error:
            raise ValueError(
                f"Invalid Landsat scene ID for {site_id}: "
                f"{record.scene_id}"
            ) from error
        if actual_wrs != expected_wrs:
            raise ValueError(
                f"Unexpected Landsat WRS for {site_id}: "
                f"{record.scene_id} is {actual_wrs[0]:03d}/"
                f"{actual_wrs[1]:03d}, expected {expected_wrs[0]:03d}/"
                f"{expected_wrs[1]:03d}."
            )


def default_engine(config: dict) -> FusionEngine:
    """Load the maintained local Python ubESTARFM API."""
    add_ubestarfm_to_path(config)
    from ubestarfm import load_model, predict_batch, save_model, train

    return FusionEngine(
        train=train,
        predict_batch=predict_batch,
        save_model=save_model,
        load_model=load_model,
    )


def _tiled_options(width: int, height: int) -> dict[str, object]:
    if width < 256 or height < 256:
        return {"tiled": False}
    return {
        "tiled": True,
        "blockxsize": 256,
        "blockysize": 256,
    }


def _output_is_valid(
    path: Path,
    site: Site,
    target: str,
    ndvi_source: str | None,
    variant: str,
) -> bool:
    if variant not in {"gapfilled", "masked"}:
        raise ValueError("Fusion variant must be gapfilled or masked.")
    if not path.exists():
        return False
    grid = GridSpec.for_site(site, 0.001)
    try:
        with rasterio.open(path) as source:
            return (
                source.shape == grid.shape
                and source.crs is not None
                and source.crs.to_epsg() == 4326
                and source.transform.almost_equals(
                    grid.transform,
                    precision=12,
                )
                and source.count == 1
                and source.dtypes[0] == "float32"
                and source.descriptions == (target,)
                and source.tags().get("processing_version")
                == processing_version_for_target(target, ndvi_source)
                and source.tags().get("fusion_variant") == variant
                and source.tags().get("target_mask_applied")
                == str(variant == "masked").lower()
            )
    except (OSError, ValueError):
        return False


def _bounded_prediction(
    prediction: np.ndarray,
    value_range: tuple[float, float],
) -> np.ndarray:
    """Retain finite predictions within the target's physical range."""
    result = np.asarray(prediction, dtype=np.float64).copy()
    lower, upper = (float(value) for value in value_range)
    if not np.isfinite([lower, upper]).all() or lower >= upper:
        raise ValueError("value_range must contain increasing finite bounds.")
    invalid = ~np.isfinite(result) | (result < lower) | (result > upper)
    result[invalid] = np.nan
    return result


def _write_fusion_variant(
    result: np.ndarray,
    output_path: Path,
    profile: dict,
    site: Site,
    target: str,
    ndvi_source: str | None,
    variant: str,
    raw_mask_path: Path,
    metadata: dict[str, object],
) -> float:
    """Atomically write one validated fusion variant."""
    valid_fraction = float(np.isfinite(result).sum() / result.size)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_name(f".{output_path.name}.tmp")
    temporary.unlink(missing_ok=True)
    try:
        with rasterio.open(temporary, "w", **profile) as output:
            output.write(result.astype(np.float32), 1)
            output.set_band_description(1, target)
            output.update_tags(
                **{
                    key: str(value)
                    for key, value in metadata.items()
                },
                processing_version=processing_version_for_target(
                    target,
                    ndvi_source,
                ),
                fusion_variant=variant,
                target_mask_applied=str(variant == "masked").lower(),
                raw_target_mask=str(raw_mask_path),
                output_valid_fraction=str(valid_fraction),
            )
        os.replace(temporary, output_path)
    finally:
        temporary.unlink(missing_ok=True)
    if not _output_is_valid(
        output_path,
        site,
        target,
        ndvi_source,
        variant,
    ):
        raise RuntimeError(f"Fusion output failed validation: {output_path}")
    return valid_fraction


def write_fusion_outputs(
    prediction,
    raw_mask_path: Path,
    gapfilled_output_path: Path,
    masked_output_path: Path,
    site: Site,
    target: str,
    ndvi_source: str | None,
    value_range: tuple[float, float],
    metadata: dict[str, object],
) -> tuple[float, float]:
    """Write physically bounded gap-filled and raw-target-masked outputs."""
    grid = GridSpec.for_site(site, 0.001)
    values = np.asarray(prediction.values, dtype=np.float64)
    profile = dict(prediction.profile)
    with rasterio.open(raw_mask_path) as mask_source:
        raw_mask = mask_source.read(1)
        if (
            mask_source.shape != values.shape
            or mask_source.crs != profile.get("crs")
            or not mask_source.transform.almost_equals(
                profile["transform"],
                precision=12,
            )
        ):
            raise ValueError("Prediction and raw target mask geometry differ.")
    if (
        values.shape != grid.shape
        or profile.get("crs") is None
        or profile["crs"].to_epsg() != 4326
        or not profile["transform"].almost_equals(
            grid.transform,
            precision=12,
        )
    ):
        raise ValueError("Fusion prediction does not match the 0.001° grid.")
    gapfilled = _bounded_prediction(values, value_range)
    masked = apply_raw_mask_and_range(values, raw_mask, value_range)
    masked_finite = np.isfinite(masked)
    if np.any(masked_finite & ~np.isfinite(gapfilled)):
        raise RuntimeError("Masked fusion support exceeds gap-filled support.")
    if not np.array_equal(masked[masked_finite], gapfilled[masked_finite]):
        raise RuntimeError("Fusion variants differ within the raw target mask.")
    profile.pop("blockxsize", None)
    profile.pop("blockysize", None)
    profile.update(
        driver="GTiff",
        height=grid.height,
        width=grid.width,
        count=1,
        dtype="float32",
        nodata=np.nan,
        compress="DEFLATE",
        predictor=3,
        **_tiled_options(grid.width, grid.height),
    )
    gapfilled_fraction = _write_fusion_variant(
        gapfilled,
        gapfilled_output_path,
        profile,
        site,
        target,
        ndvi_source,
        "gapfilled",
        raw_mask_path,
        metadata,
    )
    masked_fraction = _write_fusion_variant(
        masked,
        masked_output_path,
        profile,
        site,
        target,
        ndvi_source,
        "masked",
        raw_mask_path,
        metadata,
    )
    return gapfilled_fraction, masked_fraction


def _base_inventory_row(
    site: Site,
    target: str,
    ndvi_source: str | None,
    coarse_series: str,
    coarse: InventoryRecord,
    gapfilled_output_path: Path,
    masked_output_path: Path,
    identity: dict[str, str],
    clear_fraction_min: float,
) -> dict[str, object]:
    return {
        "site_id": site.site_id,
        "target": target,
        "ndvi_source": ndvi_source or "",
        "date": coarse.date.isoformat(),
        "coarse_series": coarse_series,
        "coarse_filled_path": str(coarse.filled_path),
        "coarse_mask_path": str(coarse.mask_path),
        "raw_valid_fraction": coarse.raw_valid_fraction,
        "output_path": str(gapfilled_output_path),
        "output_valid_fraction": "",
        "gapfilled_output_path": str(gapfilled_output_path),
        "gapfilled_valid_fraction": "",
        "masked_output_path": str(masked_output_path),
        "masked_valid_fraction": "",
        "reference_date_1": "",
        "reference_date_2": "",
        "reference_scene_1": "",
        "reference_scene_2": "",
        "model_path": "",
        "manifest_path": "",
        "cache_key": "",
        "cache_status": "",
        "joint_valid_pixels": "",
        "joint_valid_fraction": "",
        "clear_fraction_min": clear_fraction_min,
        "status": "",
        "message": "",
        "ubestarfm_version": identity["version"],
        "ubestarfm_commit": identity["commit"],
        "processing_version": processing_version_for_target(
            target,
            ndvi_source,
        ),
    }


def joint_valid_pixel_count(
    paths: list[Path],
    block_size: int,
) -> tuple[int, int]:
    """Count pixels finite across the four exact ubESTARFM references."""
    if len(paths) != 4:
        raise ValueError("Exactly four reference rasters are required.")
    if block_size < 1:
        raise ValueError("block_size must be positive.")
    count = 0
    with ExitStack() as stack:
        sources = [
            stack.enter_context(rasterio.open(path))
            for path in paths
        ]
        template = sources[0]
        for source in sources[1:]:
            if (
                source.shape != template.shape
                or source.crs != template.crs
                or not source.transform.almost_equals(
                    template.transform,
                    precision=12,
                )
            ):
                raise ValueError("Training raster geometries do not match.")
        for row_offset in range(0, template.height, block_size):
            height = min(block_size, template.height - row_offset)
            for col_offset in range(0, template.width, block_size):
                width = min(block_size, template.width - col_offset)
                window = Window(
                    col_offset,
                    row_offset,
                    width,
                    height,
                )
                valid = np.ones((height, width), dtype=bool)
                for source in sources:
                    values = source.read(1, window=window, masked=True)
                    valid &= np.isfinite(values.filled(np.nan))
                count += int(np.count_nonzero(valid))
        total = template.height * template.width
    return count, total


def run_fusion(
    *,
    site: Site,
    scratch_root: Path,
    config: dict,
    target: str,
    ndvi_source: str | None,
    start: date,
    end: date,
    workers: int,
    target_batch_size: int,
    overwrite: bool,
    expected_wrs: tuple[int, int] | None = None,
    engine: FusionEngine | None = None,
    identity: dict[str, str] | None = None,
) -> list[dict[str, object]]:
    """Run inventory-driven train-once/batch-predict fusion."""
    if start > end:
        raise ValueError("start must not follow end.")
    if workers < 1 or target_batch_size < 1:
        raise ValueError("workers and target_batch_size must be positive.")
    fine_series, coarse_series, value_range = resolve_fusion_series(
        target,
        ndvi_source,
    )
    engine = default_engine(config) if engine is None else engine
    identity = (
        ubestarfm_identity(config) if identity is None else identity
    )
    inventory_root = scratch_root / "inventory" / "gapfill"
    fine_records = read_gapfill_inventory(
        inventory_root,
        fine_series,
        site.site_id,
    )
    if expected_wrs is not None:
        validate_reference_wrs(
            fine_records,
            expected_wrs,
            site.site_id,
        )
    coarse_records = read_gapfill_inventory(
        inventory_root,
        coarse_series,
        site.site_id,
    )
    candidates = build_reference_candidates(fine_records, coarse_records)
    clear_fraction_min = float(config["clear_fraction_min"])
    references = select_reference_records(
        candidates,
        minimum_fraction=clear_fraction_min,
    )
    if len(references) < 2:
        raise RuntimeError(
            f"Fewer than two eligible references for {target}/{site.site_id}."
        )
    targets = [
        record
        for record in coarse_records
        if start <= record.date <= end
    ]
    if not targets:
        raise RuntimeError(
            f"No {coarse_series} targets in {start} through {end}."
        )
    target_by_date = {record.date: record for record in targets}
    assignments = assign_targets_to_pairs(
        references,
        [record.date for record in targets],
    )
    assigned_dates = {
        day
        for pair_dates in assignments.values()
        for day in pair_dates
    }
    rows = []
    for record in targets:
        if record.date in assigned_dates:
            continue
        gapfilled_output_path = fusion_output_path(
            scratch_root,
            target,
            ndvi_source,
            site.site_id,
            record.date,
            "gapfilled",
        )
        masked_output_path = fusion_output_path(
            scratch_root,
            target,
            ndvi_source,
            site.site_id,
            record.date,
            "masked",
        )
        row = _base_inventory_row(
            site,
            target,
            ndvi_source,
            coarse_series,
            record,
            gapfilled_output_path,
            masked_output_path,
            identity,
            clear_fraction_min,
        )
        row.update(
            status="outside_reference_support",
            message="No adjacent eligible reference pair; no extrapolation.",
        )
        rows.append(row)
    parameters = {
        "window_radius": int(config["window_radius"]),
        "patch_size": int(config["patch_size"]),
        "method": config["method"],
    }
    source_key = ndvi_source if target == "ndvi" else "none"
    cache_root = (
        scratch_root
        / "fusion_models"
        / target
        / str(source_key)
        / site.site_id
    )
    for pair, pair_dates in assignments.items():
        if not pair_dates:
            continue
        training_paths = [
            pair.first.filled_fine_path,
            pair.second.filled_fine_path,
            pair.first.filled_coarse_path,
            pair.second.filled_coarse_path,
        ]
        mask_paths = [
            pair.first.fine_mask_path,
            pair.second.fine_mask_path,
            pair.first.coarse_mask_path,
            pair.second.coarse_mask_path,
        ]
        joint_valid_pixels, total_pixels = joint_valid_pixel_count(
            training_paths,
            int(config["block_size"]),
        )
        joint_valid_fraction = joint_valid_pixels / total_pixels
        if joint_valid_pixels == 0:
            for day in pair_dates:
                record = target_by_date[day]
                gapfilled_output_path = fusion_output_path(
                    scratch_root,
                    target,
                    ndvi_source,
                    site.site_id,
                    record.date,
                    "gapfilled",
                )
                masked_output_path = fusion_output_path(
                    scratch_root,
                    target,
                    ndvi_source,
                    site.site_id,
                    record.date,
                    "masked",
                )
                row = _base_inventory_row(
                    site,
                    target,
                    ndvi_source,
                    coarse_series,
                    record,
                    gapfilled_output_path,
                    masked_output_path,
                    identity,
                    clear_fraction_min,
                )
                row.update(
                    reference_date_1=pair.first.date.isoformat(),
                    reference_date_2=pair.second.date.isoformat(),
                    reference_scene_1=pair.first.scene_id,
                    reference_scene_2=pair.second.scene_id,
                    joint_valid_pixels=0,
                    joint_valid_fraction=0.0,
                    status="outside_reference_support",
                    message=(
                        "Adjacent references contain no jointly valid pixels."
                    ),
                )
                rows.append(row)
            continue
        base_manifest = build_model_manifest(
            site_id=site.site_id,
            target=target,
            ndvi_source=ndvi_source,
            reference_dates=(
                pair.first.date.isoformat(),
                pair.second.date.isoformat(),
            ),
            scene_ids=(
                pair.first.scene_id,
                pair.second.scene_id,
            ),
            training_paths=training_paths,
            mask_paths=mask_paths,
            parameters=parameters,
            identity=identity,
        )
        if expected_wrs is not None:
            base_manifest["landsat_wrs"] = {
                "path": f"{expected_wrs[0]:03d}",
                "row": f"{expected_wrs[1]:03d}",
            }
        base_manifest["reference_support"] = {
            "clear_fraction_min": clear_fraction_min,
            "joint_valid_pixels": joint_valid_pixels,
            "joint_valid_fraction": joint_valid_fraction,
        }
        base_manifest["processing_version"] = processing_version_for_target(
            target,
            ndvi_source,
        )
        key = cache_key(base_manifest)
        manifest = base_manifest | {"cache_key": key}
        model_path = cache_root / f"{key}.npz"
        manifest_path = cache_root / f"{key}.json"
        if model_path.exists() and manifest_path.exists():
            stored = json.loads(manifest_path.read_text(encoding="utf-8"))
            if manifest_matches(stored, manifest):
                model = engine.load_model(model_path)
                cache_status = "loaded"
            else:
                model = engine.train(
                    *training_paths,
                    **parameters,
                    workers=workers,
                )
                save_model_atomically(
                    model,
                    model_path,
                    engine.save_model,
                )
                atomic_write_json(manifest, manifest_path)
                cache_status = "retrained"
        else:
            model = engine.train(
                *training_paths,
                **parameters,
                workers=workers,
            )
            save_model_atomically(
                model,
                model_path,
                engine.save_model,
            )
            atomic_write_json(manifest, manifest_path)
            cache_status = "trained"
        for batch_dates in chunked(pair_dates, target_batch_size):
            batch_records = [target_by_date[day] for day in batch_dates]
            pending = []
            for record in batch_records:
                gapfilled_output_path = fusion_output_path(
                    scratch_root,
                    target,
                    ndvi_source,
                    site.site_id,
                    record.date,
                    "gapfilled",
                )
                masked_output_path = fusion_output_path(
                    scratch_root,
                    target,
                    ndvi_source,
                    site.site_id,
                    record.date,
                    "masked",
                )
                row = _base_inventory_row(
                    site,
                    target,
                    ndvi_source,
                    coarse_series,
                    record,
                    gapfilled_output_path,
                    masked_output_path,
                    identity,
                    clear_fraction_min,
                )
                row.update(
                    reference_date_1=pair.first.date.isoformat(),
                    reference_date_2=pair.second.date.isoformat(),
                    reference_scene_1=pair.first.scene_id,
                    reference_scene_2=pair.second.scene_id,
                    model_path=str(model_path),
                    manifest_path=str(manifest_path),
                    cache_key=key,
                    cache_status=cache_status,
                    joint_valid_pixels=joint_valid_pixels,
                    joint_valid_fraction=joint_valid_fraction,
                )
                if (
                    not overwrite
                    and _output_is_valid(
                        gapfilled_output_path,
                        site,
                        target,
                        ndvi_source,
                        "gapfilled",
                    )
                    and _output_is_valid(
                        masked_output_path,
                        site,
                        target,
                        ndvi_source,
                        "masked",
                    )
                ):
                    with rasterio.open(gapfilled_output_path) as output:
                        gapfilled_fraction = output.tags().get(
                            "output_valid_fraction",
                            "",
                        )
                    with rasterio.open(masked_output_path) as output:
                        masked_fraction = output.tags().get(
                            "output_valid_fraction",
                            "",
                        )
                    row.update(
                        output_valid_fraction=gapfilled_fraction,
                        gapfilled_valid_fraction=gapfilled_fraction,
                        masked_valid_fraction=masked_fraction,
                        status="skipped_valid",
                        message="ok",
                    )
                    rows.append(row)
                else:
                    pending.append(
                        (
                            record,
                            gapfilled_output_path,
                            masked_output_path,
                            row,
                        )
                    )
            if not pending:
                continue
            predictions = engine.predict_batch(
                model,
                [record.filled_path for record, _, _, _ in pending],
                value_range=value_range,
                workers=workers,
            )
            if len(predictions) != len(pending):
                raise RuntimeError(
                    "ubESTARFM returned an unexpected prediction count."
                )
            for (
                record,
                gapfilled_output_path,
                masked_output_path,
                row,
            ), prediction in zip(
                pending,
                predictions,
                strict=True,
            ):
                (
                    gapfilled_valid_fraction,
                    masked_valid_fraction,
                ) = write_fusion_outputs(
                    prediction,
                    record.mask_path,
                    gapfilled_output_path,
                    masked_output_path,
                    site,
                    target,
                    ndvi_source,
                    value_range,
                    {
                        "site_id": site.site_id,
                        "target": target,
                        "ndvi_source": ndvi_source or "",
                        "target_date": record.date.isoformat(),
                        "reference_date_1": pair.first.date.isoformat(),
                        "reference_date_2": pair.second.date.isoformat(),
                        "reference_scene_1": pair.first.scene_id,
                        "reference_scene_2": pair.second.scene_id,
                        "model_manifest": manifest_path,
                        "model_cache_key": key,
                        "ubestarfm_version": identity["version"],
                        "ubestarfm_commit": identity["commit"],
                        "clear_fraction_min": clear_fraction_min,
                        "joint_valid_pixels": joint_valid_pixels,
                        "joint_valid_fraction": joint_valid_fraction,
                        **parameters,
                    },
                )
                row.update(
                    output_valid_fraction=gapfilled_valid_fraction,
                    gapfilled_valid_fraction=gapfilled_valid_fraction,
                    masked_valid_fraction=masked_valid_fraction,
                    status="fused",
                    message="ok",
                )
                rows.append(row)
    rows.sort(key=lambda row: row["date"])
    inventory_path = (
        scratch_root
        / "inventory"
        / "fusion"
        / (
            f"fusion_{target}_{source_key}_{site.site_id}_"
            f"{start:%Y%m%d}_{end:%Y%m%d}.csv"
        )
    )
    atomic_write_csv(rows, inventory_path, FUSION_INVENTORY_FIELDS)
    return rows


def available_cpus() -> int:
    """Count the processors that this process may use; a PBS job sees its own share."""
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return os.cpu_count() or 1


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-id", required=True)
    parser.add_argument("--target", choices=("lst", "ndvi"), required=True)
    parser.add_argument("--ndvi-source", choices=("modis", "viirs"))
    parser.add_argument("--year", type=int, help="fuse one year of the download period")
    parser.add_argument("--start-date", type=date.fromisoformat)
    parser.add_argument("--end-date", type=date.fromisoformat)
    parser.add_argument(
        "--workers",
        type=int,
        help="threads; by default fusion.workers of the settings or the available processors",
    )
    parser.add_argument("--target-batch-size", type=int)
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    validate_target_arguments(args.target, args.ndvi_source)
    full_config = load_config(CONFIG_PATH)
    fusion_config = load_fusion_config(CONFIG_PATH)
    site = get_site(Path(full_config["paths"]["site_table"]), args.site_id)
    start, end = requested_period(args.year, args.start_date, args.end_date)
    scratch_root = Path(full_config["paths"]["scratch_root"])
    fine_series, coarse_series, _ = resolve_fusion_series(args.target, args.ndvi_source)
    for series in (coarse_series, fine_series):
        require_full_gapfill(scratch_root / "inventory" / "gapfill", series, site.site_id)
    workers = (
        min(int(fusion_config["workers"]), available_cpus())
        if args.workers is None
        else args.workers
    )
    target_batch_size = (
        int(fusion_config["target_batch_size"])
        if args.target_batch_size is None
        else args.target_batch_size
    )
    rows = run_fusion(
        site=site,
        scratch_root=scratch_root,
        config=fusion_config,
        target=args.target,
        ndvi_source=args.ndvi_source,
        start=start,
        end=end,
        workers=workers,
        target_batch_size=target_batch_size,
        overwrite=args.overwrite,
        expected_wrs=target_landsat_wrs(site),
    )
    counts: dict[str, int] = {}
    for row in rows:
        status = str(row["status"])
        counts[status] = counts.get(status, 0) + 1
    print(
        f"Fusion completed for {args.site_id}/{args.target}: {counts}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
