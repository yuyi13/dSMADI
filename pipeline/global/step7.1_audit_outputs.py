#!/usr/bin/env python3
"""
Script: step7.1_audit_outputs.py
Objective: Check coverage, grids, and versions of the products of one workflow level and write a provenance record.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: workflow_config.yaml, the paths file, and the inventories, rasters, tables, and figures of the audited level.
Outputs: <result_root>/audit_<level>_<source>.csv and provenance_<level>_<source>.txt, with the site ID at the end for one site; exit status 1 when a check fails.
Usage: python pipeline/global/step7.1_audit_outputs.py --level moderate|gapfill|fusion|highres|evaluation [--ndvi-source modis|viirs] [--site-id US-Mo3]
Dependencies: numba, numpy, pyyaml, rasterio; ubestarfm and git for the levels fusion, highres, and evaluation
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from datetime import date, datetime, timedelta, timezone
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
import rasterio

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "functions"))

from fusion_common import load_fusion_config, ubestarfm_identity  # noqa: E402
from global_common import (  # noqa: E402
    GridSpec,
    Site,
    atomic_write_csv,
    landsat_wrs_from_scene_id,
    load_config,
    recorded_landsat_scenes,
    select_sites,
    target_landsat_wrs,
)


CONFIG_PATH = ROOT / "workflow_config.yaml"
LANDSAT_PREPARED_VERSION = "landsat_c2_l2_target_wrs_0p001_v2"
LANDSAT_GAPFILL_VERSION = "sg_gapfill_target_wrs_v2"
LANDSAT_NDVI_GAPFILL_VERSION = (
    "sg_gapfill_landsat_ndvi_sg3m_min3_target_wrs_v3"
)
MODERATE_GAPFILL_VERSION = "sg_gapfill_v1"
LANDSAT_LST_GAPFILL_VERSION = (
    "sg_gapfill_landsat_lst_sg3m_min3_target_wrs_v1"
)
MODIS_LST_GAPFILL_VERSION = (
    "sg_gapfill_mod21a1d_sg31_min5_0p001_v1"
)
MODIS_NDVI_GAPFILL_VERSION = (
    "sg_gapfill_mcd43a4_all_processed_sg31_min5_0p001_v3"
)
VIIRS_NDVI_GAPFILL_VERSION = (
    "sg_gapfill_vnp43ia4_all_processed_0p001_v2"
)
SMADI_PROCESSING_VERSIONS = {
    "modis": "smadi_global_modis_lst_ndvi_sg31_sg3m_v6",
    "viirs": "smadi_global_vnp43ia4_all_processed_lst_sg31_sg3m_v5",
}


def gapfill_key(row: dict) -> str:
    """Build a stable gap-fill record identity."""
    parts = [
        row.get("series", ""),
        row.get("site_id", ""),
        row.get("date", ""),
    ]
    if row.get("scene_id"):
        parts.append(row["scene_id"])
    return "/".join(parts)


def fusion_key(row: dict) -> str:
    """Build a stable daily fusion identity."""
    source = row.get("ndvi_source", "") if row.get("target") == "ndvi" else ""
    return "/".join(
        [
            row.get("target", ""),
            source,
            row.get("site_id", ""),
            row.get("date", ""),
        ]
    )


def deduplicate_by_key(rows: list[dict], key_function) -> list[dict]:
    """Prefer successful restart records for repeated stable identities."""
    priorities = {
        "computed": 6,
        "fused": 6,
        "gap_filled": 6,
        "skipped_valid": 5,
        "edge_copied": 4,
        "incomplete_window_copied": 4,
        "outside_reference_support": 3,
        "missing_source": 2,
        "failed": 1,
    }
    selected = {}
    for index, row in enumerate(rows):
        key = key_function(row)
        score = (priorities.get(row.get("status", ""), 0), index)
        if key not in selected or score > selected[key][0]:
            selected[key] = (score, row)
    return [item[1] for item in selected.values()]


def audit_expected_identities(
    rows: list[dict],
    expected: set[str],
    key_function,
    label: str,
) -> list[str]:
    """Require exact expected record identities for one processing stage."""
    present = {key_function(row) for row in rows}
    errors = []
    missing = expected - present
    unexpected = present - expected
    if missing:
        errors.append(f"incomplete_{label}:{len(missing)}")
    if unexpected:
        errors.append(f"unexpected_{label}:{len(unexpected)}")
    return errors


def expected_gapfill_identities(
    scratch_root: Path,
    series: str,
    site_id: str,
    wrs_path: int | None = None,
    wrs_row: int | None = None,
) -> set[str]:
    """Discover exact source identities that must have gap-fill records."""
    identities = set()
    if series.startswith("landsat_"):
        variable = series.removeprefix("landsat_")
        root = (
            scratch_root
            / "prepared"
            / "landsat"
            / site_id
            / variable
            / "aligned"
        )
        pattern = re.compile(
            rf"^{re.escape(variable)}_{re.escape(site_id)}_"
            r"(\d{4}-\d{2}-\d{2})_(.+)_0p001\.tif$"
        )
        for path in root.rglob("*_0p001.tif"):
            match = pattern.match(path.name)
            if match:
                if wrs_path is None or wrs_row is None:
                    raise ValueError(
                        f"Target WRS is required for {series}/{site_id}."
                    )
                actual_wrs = landsat_wrs_from_scene_id(match.group(2))
                if actual_wrs != (wrs_path, wrs_row):
                    continue
                identities.add(
                    gapfill_key(
                        {
                            "series": series,
                            "site_id": site_id,
                            "date": match.group(1),
                            "scene_id": match.group(2),
                        }
                    )
                )
        return identities
    root = scratch_root / "raw" / "gee" / series / site_id
    pattern = re.compile(r"_(\d{8})_0p001\.tif$")
    for path in root.rglob("*_0p001.tif"):
        match = pattern.search(path.name)
        if match:
            compact = match.group(1)
            identities.add(
                gapfill_key(
                    {
                        "series": series,
                        "site_id": site_id,
                        "date": (
                            f"{compact[:4]}-{compact[4:6]}-{compact[6:]}"
                        ),
                    }
                )
            )
    return identities


def audit_gapfill_rows(
    rows: list[dict],
    target_wrs_by_site: dict[str, tuple[int, int]] | None = None,
) -> list[str]:
    """Validate declared SG settings, support rules, and record consistency."""
    errors = []
    landsat_dates = Counter()
    for row in rows:
        key = gapfill_key(row)
        series = row.get("series", "")
        if series.startswith("landsat_"):
            if series == "landsat_lst":
                expected_window = 91
                expected_version = LANDSAT_LST_GAPFILL_VERSION
            elif series == "landsat_ndvi":
                expected_window = 91
                expected_version = LANDSAT_NDVI_GAPFILL_VERSION
            else:
                expected_window = 5
                expected_version = LANDSAT_GAPFILL_VERSION
            expected_minimum = 3
            landsat_dates[
                (
                    row.get("site_id", ""),
                    series,
                    row.get("date", ""),
                )
            ] += 1
            try:
                actual_wrs = landsat_wrs_from_scene_id(
                    row.get("scene_id", "")
                )
            except ValueError:
                errors.append(f"invalid_landsat_scene_id:{key}")
                continue
            if target_wrs_by_site is not None:
                expected_wrs = target_wrs_by_site.get(
                    row.get("site_id", "")
                )
                if expected_wrs is None or actual_wrs != expected_wrs:
                    errors.append(f"unexpected_landsat_wrs:{key}")
            if (
                row.get("wrs_path") != f"{actual_wrs[0]:03d}"
                or row.get("wrs_row") != f"{actual_wrs[1]:03d}"
            ):
                errors.append(f"invalid_landsat_wrs_lineage:{key}")
        else:
            expected_window = (
                31
                if series in {"modis_lst", "modis_ndvi"}
                else 17
            )
            expected_minimum = 5
            expected_version = (
                MODIS_LST_GAPFILL_VERSION
                if series == "modis_lst"
                else (
                    MODIS_NDVI_GAPFILL_VERSION
                    if series == "modis_ndvi"
                    else (
                        VIIRS_NDVI_GAPFILL_VERSION
                        if series == "viirs_ndvi"
                        else MODERATE_GAPFILL_VERSION
                    )
                )
            )
        if int(row.get("window_size", 0)) != expected_window:
            errors.append(f"invalid_gapfill_window:{key}")
            continue
        if series in {
            "landsat_lst",
            "landsat_ndvi",
            "modis_lst",
            "modis_ndvi",
        } and (
            row.get("window_basis") != "calendar_days"
        ):
            errors.append(f"invalid_gapfill_window_basis:{key}")
        if series in {"landsat_lst", "landsat_ndvi"}:
            try:
                if int(row.get("window_observation_count", 0)) < 1:
                    errors.append(
                        f"invalid_gapfill_window_observations:{key}"
                    )
            except ValueError:
                errors.append(f"invalid_gapfill_window_observations:{key}")
        if int(row.get("polynomial_order", 0)) != 2:
            errors.append(f"invalid_gapfill_polynomial:{key}")
        if int(row.get("minimum_valid", 0)) != expected_minimum:
            errors.append(f"invalid_gapfill_minimum:{key}")
        if row.get("require_both_sides", "").lower() != "true":
            errors.append(f"invalid_gapfill_side_rule:{key}")
        if row.get("allow_edge_extrapolation", "").lower() != "false":
            errors.append(f"invalid_gapfill_edge_rule:{key}")
        if row.get("observed_values_preserved", "").lower() != "true":
            errors.append(f"unverified_observation_preservation:{key}")
        if row.get("processing_version") != expected_version:
            errors.append(f"invalid_gapfill_processing_version:{key}")
        for field in ("raw_path", "filled_path", "mask_path"):
            value = row.get(field, "")
            if not value or not Path(value).exists():
                errors.append(f"missing_gapfill_file:{key}:{field}")
        try:
            raw_fraction = float(row.get("raw_valid_fraction", "nan"))
            filled_fraction = float(
                row.get("filled_valid_fraction", "nan")
            )
            filled_pixels = int(row.get("filled_pixels", -1))
            if (
                not np.isfinite(raw_fraction)
                or not np.isfinite(filled_fraction)
                or filled_fraction < raw_fraction
            ):
                errors.append(f"invalid_gapfill_fraction:{key}")
            if filled_pixels < 0:
                errors.append(f"invalid_gapfill_count:{key}")
            rejected = int(
                row.get("rejected_out_of_range_pixels", "0") or "0"
            )
            if rejected < 0:
                errors.append(f"invalid_gapfill_rejected_count:{key}")
        except ValueError:
            errors.append(f"invalid_gapfill_metrics:{key}")
    errors.extend(
        f"duplicate_landsat_date:{site_id}/{series}/{day}"
        for (site_id, series, day), count in landsat_dates.items()
        if count > 1
    )
    return errors


LST_FUSION_PROCESSING_VERSION = (
    "python_ubestarfm_target_wrs_dual_lst_sg31_sg3m_v4"
)
NDVI_FUSION_PROCESSING_VERSIONS = {
    "modis": "python_ubestarfm_modis_ndvi_sg31_sg3m_v4",
    "viirs": "python_ubestarfm_viirs_ndvi_sg17_sg3m_v4",
}


def fusion_processing_version(
    target: str,
    ndvi_source: str | None = None,
) -> str:
    """Return the audited target- and source-specific fusion version."""
    if target == "lst" and ndvi_source in {None, ""}:
        return LST_FUSION_PROCESSING_VERSION
    if target == "ndvi" and ndvi_source in NDVI_FUSION_PROCESSING_VERSIONS:
        return NDVI_FUSION_PROCESSING_VERSIONS[str(ndvi_source)]
    raise ValueError(
        f"Unsupported fusion target/source: {target}/{ndvi_source}"
    )


def audit_model_manifest(
    manifest: dict,
    expected_wrs: tuple[int, int] | None = None,
) -> list[str]:
    """Validate model identity, parameters, references, and fingerprints."""
    required_paths = (
        ("cache_key",),
        ("site_id",),
        ("target",),
        ("reference_dates",),
        ("scene_ids",),
        ("parameters", "window_radius"),
        ("parameters", "patch_size"),
        ("parameters", "method"),
        ("reference_support", "clear_fraction_min"),
        ("reference_support", "joint_valid_pixels"),
        ("reference_support", "joint_valid_fraction"),
        ("ubestarfm", "version"),
        ("ubestarfm", "commit"),
        ("ubestarfm", "repo"),
        ("fingerprints",),
    )
    for keys in required_paths:
        value = manifest
        for key in keys:
            if not isinstance(value, dict) or key not in value:
                return [
                    "missing_model_provenance:" + ".".join(keys)
                ]
            value = value[key]
    if len(str(manifest["cache_key"])) != 24:
        return ["invalid_model_provenance:cache_key"]
    if len(str(manifest["ubestarfm"]["commit"])) != 40:
        return ["invalid_model_provenance:ubestarfm.commit"]
    if (
        len(manifest["reference_dates"]) != 2
        or len(manifest["scene_ids"]) != 2
    ):
        return ["invalid_model_provenance:reference_identity"]
    support = manifest["reference_support"]
    if float(support["clear_fraction_min"]) != 0.8:
        return ["invalid_model_provenance:clear_fraction_min"]
    if (
        int(support["joint_valid_pixels"]) < 1
        or float(support["joint_valid_fraction"]) <= 0
    ):
        return ["invalid_model_provenance:joint_reference_support"]
    if expected_wrs is not None:
        wrs = manifest.get("landsat_wrs")
        if not isinstance(wrs, dict):
            return ["missing_model_provenance:landsat_wrs"]
        if (
            wrs.get("path") != f"{expected_wrs[0]:03d}"
            or wrs.get("row") != f"{expected_wrs[1]:03d}"
        ):
            return ["invalid_model_provenance:landsat_wrs"]
        expected_version = fusion_processing_version(
            str(manifest.get("target", "")),
            manifest.get("ndvi_source"),
        )
        if manifest.get("processing_version") != expected_version:
            return ["invalid_model_provenance:processing_version"]
        for scene_id in manifest["scene_ids"]:
            try:
                actual_wrs = landsat_wrs_from_scene_id(scene_id)
            except ValueError:
                return [
                    f"invalid_model_reference_scene_id:{scene_id}"
                ]
            if actual_wrs != expected_wrs:
                return [
                    f"unexpected_model_reference_wrs:{scene_id}"
                ]
    fingerprints = manifest["fingerprints"]
    if not isinstance(fingerprints, list) or len(fingerprints) != 8:
        return ["invalid_model_provenance:fingerprints"]
    for fingerprint in fingerprints:
        path = Path(fingerprint.get("path", ""))
        if not path.exists():
            return [f"missing_model_input:{path}"]
        if path.stat().st_size != int(fingerprint.get("size", -1)):
            return [f"changed_model_input:{path}:size"]
        if file_sha256(path) != fingerprint.get("sha256"):
            return [f"changed_model_input:{path}:sha256"]
    return []


def audit_fusion_raster_tags(
    path: Path,
    variant: str,
    expected_wrs: tuple[int, int] | None = None,
) -> list[str]:
    """Require variant, reference-support, pair, and runtime metadata."""
    if variant not in {"gapfilled", "masked"}:
        raise ValueError("Fusion variant must be gapfilled or masked.")
    required = (
        "raw_target_mask",
        "model_manifest",
        "reference_date_1",
        "reference_date_2",
        "ubestarfm_version",
        "ubestarfm_commit",
        "method",
        "window_radius",
        "patch_size",
        "clear_fraction_min",
        "joint_valid_pixels",
        "joint_valid_fraction",
    )
    with rasterio.open(path) as source:
        tags = source.tags()
    for key in required:
        if not tags.get(key):
            return [f"missing_fusion_tag:{path}:{key}"]
    try:
        expected_version = fusion_processing_version(
            tags.get("target", ""),
            tags.get("ndvi_source"),
        )
    except ValueError:
        return [f"invalid_fusion_target:{path}"]
    if tags.get("processing_version") != expected_version:
        return [f"invalid_fusion_processing_version:{path}"]
    if tags.get("fusion_variant") != variant:
        return [f"invalid_fusion_variant:{path}"]
    if tags.get("target_mask_applied") != str(variant == "masked").lower():
        return [f"invalid_fusion_mask_contract:{path}"]
    if float(tags.get("clear_fraction_min", "nan")) != 0.8:
        return [f"invalid_fusion_clear_fraction:{path}"]
    if (
        int(tags.get("joint_valid_pixels", "0")) < 1
        or float(tags.get("joint_valid_fraction", "nan")) <= 0
    ):
        return [f"invalid_fusion_joint_reference_support:{path}"]
    if expected_wrs is not None:
        for key in ("reference_scene_1", "reference_scene_2"):
            scene_id = tags.get(key, "")
            try:
                actual_wrs = landsat_wrs_from_scene_id(scene_id)
            except ValueError:
                return [
                    f"invalid_fusion_reference_scene_id:{path}:{key}"
                ]
            if actual_wrs != expected_wrs:
                return [
                    f"unexpected_fusion_reference_wrs:{path}:{key}"
                ]
    return []


def inventory_key(row: dict) -> str:
    """Build a stable daily product key."""
    return "/".join(
        [
            row.get("site_id", ""),
            row.get("ndvi_source", ""),
            row.get("scale", row.get("product", "")),
            row.get("date", ""),
        ]
    )


def audit_inventory_rows(rows: list[dict]) -> list[str]:
    """Reject duplicate daily records and explicit processing failures."""
    errors = []
    keys = Counter(inventory_key(row) for row in rows)
    errors.extend(
        f"duplicate:{key}"
        for key, count in keys.items()
        if count > 1
    )
    errors.extend(
        f"failed:{inventory_key(row)}"
        for row in rows
        if row.get("status") == "failed"
    )
    return errors


def audit_required_combinations(
    rows: list[dict],
    site_ids: list[str],
    ndvi_sources: list[str],
    scales: list[str],
) -> list[str]:
    """Require at least one row for every site/source/scale combination."""
    present = {
        (
            row.get("site_id"),
            row.get("ndvi_source"),
            row.get("scale"),
        )
        for row in rows
        if row.get("status") in {"computed", "skipped_valid"}
    }
    errors = []
    for site_id in site_ids:
        for source in ndvi_sources:
            for scale in scales:
                if (site_id, source, scale) not in present:
                    errors.append(
                        f"missing_combination:{site_id}/{source}/{scale}"
                    )
    return errors


def inclusive_dates(start: date, end: date) -> set[str]:
    """Return every ISO date in an inclusive interval."""
    return {
        (start + timedelta(days=offset)).isoformat()
        for offset in range((end - start).days + 1)
    }


def audit_exact_index_dates(
    rows: list[dict],
    site_ids: list[str],
    ndvi_sources: list[str],
    scales: list[str],
    start: date,
    end: date,
) -> list[str]:
    """Require one explicit index outcome for every analysis date."""
    expected = inclusive_dates(start, end)
    errors = []
    for site_id in site_ids:
        for source in ndvi_sources:
            for scale in scales:
                selected = {
                    row.get("date", "")
                    for row in rows
                    if row.get("site_id") == site_id
                    and row.get("ndvi_source") == source
                    and row.get("scale") == scale
                }
                missing = expected - selected
                unexpected = selected - expected
                key = f"{site_id}/{source}/{scale}"
                if missing:
                    errors.append(
                        f"incomplete_dates:{key}:{len(missing)}"
                    )
                if unexpected:
                    errors.append(
                        f"unexpected_dates:{key}:{len(unexpected)}"
                    )
    return errors


def validate_grid_file(
    path: Path,
    site: Site,
    resolution: float,
) -> tuple[bool, str]:
    """Validate a raster against one exact approved geographic grid."""
    if not path.exists():
        return False, "missing"
    grid = GridSpec.for_site(site, resolution)
    with rasterio.open(path) as dataset:
        if (dataset.height, dataset.width) != grid.shape:
            return False, "shape"
        if dataset.crs is None or dataset.crs.to_epsg() != 4326:
            return False, "crs"
        if not dataset.transform.almost_equals(grid.transform, precision=12):
            return False, "transform"
        if dataset.count < 1:
            return False, "bands"
    return True, "ok"


def audit_raster_values(
    path: Path,
    lower: float,
    upper: float,
    forbidden_values: tuple[float, ...] = (),
) -> list[str]:
    """Reject finite raster values outside a physical range or fill signature."""
    errors = []
    try:
        with rasterio.open(path) as source:
            for _, window in source.block_windows(1):
                values = source.read(1, window=window, masked=True)
                finite = np.asarray(values.compressed())
                finite = finite[np.isfinite(finite)]
                if not finite.size:
                    continue
                if finite.min() < lower or finite.max() > upper:
                    errors.append(f"invalid_raster_value_range:{path}")
                    break
                if any(
                    np.any(finite == forbidden)
                    for forbidden in forbidden_values
                ):
                    errors.append(f"forbidden_raster_fill_value:{path}")
                    break
    except (OSError, ValueError) as error:
        errors.append(f"unreadable_raster_values:{path}:{error}")
    return errors


def audit_landsat_raster_tags(
    path: Path,
    wrs_path: int,
    wrs_row: int,
    processing_version: str,
) -> list[str]:
    """Require exact target-WRS and processing-version raster lineage."""
    try:
        with rasterio.open(path) as source:
            tags = source.tags()
    except (OSError, ValueError) as error:
        return [f"unreadable_landsat_tags:{path}:{error}"]
    errors = []
    if tags.get("processing_version") != processing_version:
        errors.append(f"invalid_landsat_processing_version:{path}")
    if (
        tags.get("wrs_path") != f"{wrs_path:03d}"
        or tags.get("wrs_row") != f"{wrs_row:03d}"
    ):
        errors.append(f"invalid_landsat_wrs_tags:{path}")
    return errors


def audit_landsat_source_tree(
    scratch_root: Path,
    site_id: str,
    series: str,
    wrs_path: int,
    wrs_row: int,
) -> list[str]:
    """Reject non-target WRS files remaining in a prepared Landsat tree."""
    variable = series.removeprefix("landsat_")
    root = (
        scratch_root
        / "prepared"
        / "landsat"
        / site_id
        / variable
        / "aligned"
    )
    errors = []
    pattern = re.compile(
        rf"^{re.escape(variable)}_{re.escape(site_id)}_"
        r"\d{4}-\d{2}-\d{2}_(.+)_0p001\.tif$"
    )
    for path in root.rglob("*_0p001.tif"):
        match = pattern.match(path.name)
        if match is None:
            continue
        try:
            actual_wrs = landsat_wrs_from_scene_id(match.group(1))
        except ValueError:
            errors.append(f"invalid_landsat_source_identity:{path}")
            continue
        if actual_wrs != (wrs_path, wrs_row):
            errors.append(f"unexpected_landsat_source_wrs:{path}")
    return errors


def audit_nonempty_files(paths: list[Path]) -> list[str]:
    """Reject missing or zero-byte required files."""
    errors = []
    for path in paths:
        if not path.exists():
            errors.append(f"missing_file:{path}")
        elif path.stat().st_size == 0:
            errors.append(f"empty_file:{path}")
    return errors


def read_csv_rows(paths: list[Path]) -> list[dict]:
    """Read all existing CSV files."""
    rows = []
    for path in paths:
        if not path.exists():
            continue
        with path.open(newline="", encoding="utf-8-sig") as handle:
            rows.extend(csv.DictReader(handle))
    return rows


def inventory_recency_key(path: Path) -> tuple[int, str]:
    """Order inventory files from oldest to newest for restart precedence."""
    return path.stat().st_mtime_ns, path.name


def audit_gapfill_level(
    config: dict,
    sites: list[Site],
    ndvi_source: str,
) -> list[str]:
    """Audit all SG inventories and exact 0.001-degree support rasters."""
    scratch_root = Path(config["paths"]["scratch_root"])
    inventory_root = scratch_root / "inventory" / "gapfill"
    ndvi_series = (
        "modis_ndvi" if ndvi_source == "modis" else "viirs_ndvi"
    )
    required_series = (
        "modis_lst",
        ndvi_series,
        "landsat_lst",
        "landsat_ndvi",
    )
    site_by_id = {site.site_id: site for site in sites}
    target_wrs_by_site = {
        site.site_id: target_landsat_wrs(site)
        for site in sites
    }
    start_token = str(config["dates"]["download_start"]).replace("-", "")
    end_token = str(config["dates"]["download_end"]).replace("-", "")
    paths = [
        inventory_root
        / f"{series}_{site.site_id}_{start_token}_{end_token}.csv"
        for site in sites
        for series in required_series
    ]
    errors = []
    for path in paths:
        if not path.is_file():
            errors.append(f"missing_gapfill_inventory:{path.name}")
    rows = read_csv_rows(paths)
    rows = deduplicate_by_key(rows, gapfill_key)
    errors.extend(
        audit_gapfill_rows(
            rows,
            target_wrs_by_site=target_wrs_by_site,
        )
    )
    for site in sites:
        for series in required_series:
            selected = [
                row
                for row in rows
                if row.get("site_id") == site.site_id
                and row.get("series") == series
            ]
            expected = expected_gapfill_identities(
                scratch_root,
                series,
                site.site_id,
                *(
                    target_wrs_by_site[site.site_id]
                    if series.startswith("landsat_")
                    else (None, None)
                ),
            )
            if not expected:
                errors.append(
                    f"missing_gapfill_source:{series}/{site.site_id}"
                )
                continue
            if series.startswith("landsat_"):
                record = recorded_landsat_scenes(config, site.site_id)
                if record is not None and len(expected) != record:
                    errors.append(
                        f"invalid_landsat_source_count:{series}/"
                        f"{site.site_id}:{len(expected)}"
                    )
            errors.extend(
                audit_expected_identities(
                    selected,
                    expected,
                    gapfill_key,
                    f"gapfill:{series}/{site.site_id}",
                )
            )
            if series.startswith("landsat_"):
                errors.extend(
                    audit_landsat_source_tree(
                        scratch_root,
                        site.site_id,
                        series,
                        *target_wrs_by_site[site.site_id],
                    )
                )
    for row in rows:
        if row.get("status") == "failed":
            errors.append(f"failed_gapfill:{gapfill_key(row)}")
            continue
        site = site_by_id.get(row.get("site_id"))
        if site is None:
            errors.append(f"unknown_gapfill_site:{gapfill_key(row)}")
            continue
        for field in ("raw_path", "filled_path", "mask_path"):
            value = row.get(field)
            if not value or not Path(value).exists():
                continue
            valid, reason = validate_grid_file(
                Path(value),
                site,
                0.001,
            )
            if not valid:
                errors.append(
                    f"invalid_gapfill_grid:{gapfill_key(row)}:"
                    f"{field}:{reason}"
                )
        if row.get("series", "").startswith("landsat_"):
            wrs_path, wrs_row = target_wrs_by_site[site.site_id]
            gapfill_version = (
                LANDSAT_LST_GAPFILL_VERSION
                if row["series"] == "landsat_lst"
                else LANDSAT_NDVI_GAPFILL_VERSION
            )
            for field, version in (
                ("raw_path", LANDSAT_PREPARED_VERSION),
                ("filled_path", gapfill_version),
                ("mask_path", gapfill_version),
            ):
                value = row.get(field, "")
                if value and Path(value).exists():
                    errors.extend(
                        audit_landsat_raster_tags(
                            Path(value),
                            wrs_path,
                            wrs_row,
                            version,
                        )
                    )
            if row["series"] == "landsat_lst":
                lower, upper = 250.0, 350.0
                forbidden = (149.0,)
            else:
                lower, upper = -1.0, 1.0
                forbidden = ()
            for field in ("raw_path", "filled_path"):
                value = row.get(field, "")
                if value and Path(value).exists():
                    errors.extend(
                        audit_raster_values(
                            Path(value),
                            lower,
                            upper,
                            forbidden,
                        )
                    )
        mask_value = row.get("mask_path")
        if mask_value and Path(mask_value).exists():
            with rasterio.open(mask_value) as mask:
                values = mask.read(1)
                if (
                    mask.count != 1
                    or mask.dtypes[0] != "uint8"
                    or not np.isin(values, [0, 1]).all()
                ):
                    errors.append(
                        f"invalid_gapfill_mask:{gapfill_key(row)}"
                    )
    return errors


def audit_fusion_level(
    config: dict,
    sites: list[Site],
    ndvi_source: str,
) -> list[str]:
    """Audit fusion inventories, model manifests, output tags, and grids."""
    errors = audit_gapfill_level(config, sites, ndvi_source)
    scratch_root = Path(config["paths"]["scratch_root"])
    inventory_root = scratch_root / "inventory" / "fusion"
    site_by_id = {site.site_id: site for site in sites}
    target_wrs_by_site = {
        site.site_id: target_landsat_wrs(site)
        for site in sites
    }
    paths = sorted(
        inventory_root.glob("fusion_*.csv"),
        key=inventory_recency_key,
    )
    if not paths:
        return [*errors, "missing_fusion_inventories"]
    # The folder can hold inventories of sites that are not audited here.
    rows = [
        row
        for row in read_csv_rows(paths)
        if row.get("ndvi_source") in {"", ndvi_source}
        and row.get("site_id") in site_by_id
    ]
    rows = deduplicate_by_key(rows, fusion_key)
    for site in sites:
        for target, series in (
            ("lst", "modis_lst"),
            (
                "ndvi",
                "modis_ndvi"
                if ndvi_source == "modis"
                else "viirs_ndvi",
            ),
        ):
            expected_gapfill = expected_gapfill_identities(
                scratch_root,
                series,
                site.site_id,
                *(
                    target_wrs_by_site[site.site_id]
                    if series.startswith("landsat_")
                    else (None, None)
                ),
            )
            expected = {
                fusion_key(
                    {
                        "target": target,
                        "ndvi_source": (
                            ndvi_source if target == "ndvi" else ""
                        ),
                        "site_id": site.site_id,
                        "date": key.split("/")[2],
                    }
                )
                for key in expected_gapfill
            }
            selected = [
                row
                for row in rows
                if row.get("site_id") == site.site_id
                and row.get("target") == target
            ]
            errors.extend(
                audit_expected_identities(
                    selected,
                    expected,
                    fusion_key,
                    f"fusion:{target}/{site.site_id}",
                )
            )
    seen_manifests = set()
    for row in rows:
        status = row.get("status")
        if status not in {
            "fused",
            "skipped_valid",
            "outside_reference_support",
        }:
            errors.append(
                "failed_fusion:"
                f"{row.get('target', '')}/{row.get('site_id', '')}/"
                f"{row.get('date', '')}"
            )
            continue
        if status == "outside_reference_support":
            continue
        if float(row.get("clear_fraction_min", "nan")) != 0.8:
            errors.append(
                "invalid_fusion_clear_fraction:"
                f"{row.get('target', '')}/{row.get('site_id', '')}/"
                f"{row.get('date', '')}"
            )
        if int(row.get("joint_valid_pixels", "0") or "0") < 1:
            errors.append(
                "invalid_fusion_joint_reference_support:"
                f"{row.get('target', '')}/{row.get('site_id', '')}/"
                f"{row.get('date', '')}"
            )
        manifest_value = row.get("manifest_path", "")
        if manifest_value and manifest_value not in seen_manifests:
            manifest_path = Path(manifest_value)
            seen_manifests.add(manifest_value)
            if not manifest_path.exists():
                errors.append(f"missing_model_manifest:{manifest_path}")
            else:
                manifest = json.loads(
                    manifest_path.read_text(encoding="utf-8")
                )
                manifest_site_id = manifest.get("site_id", "")
                expected_wrs = target_wrs_by_site.get(manifest_site_id)
                if expected_wrs is None:
                    errors.append(
                        f"unknown_model_manifest_site:{manifest_site_id}"
                    )
                else:
                    errors.extend(
                        audit_model_manifest(
                            manifest,
                            expected_wrs=expected_wrs,
                        )
                    )
        site = site_by_id.get(row.get("site_id"))
        if site is None:
            errors.append(f"unknown_fusion_site:{row.get('site_id', '')}")
            continue
        if row.get("output_path") != row.get("gapfilled_output_path"):
            errors.append(
                "invalid_default_fusion_path:"
                f"{row.get('target', '')}/{row.get('site_id', '')}/"
                f"{row.get('date', '')}"
            )
        try:
            gapfilled_fraction = float(
                row.get("gapfilled_valid_fraction", "nan")
            )
            masked_fraction = float(row.get("masked_valid_fraction", "nan"))
            if (
                not np.isfinite(gapfilled_fraction)
                or not np.isfinite(masked_fraction)
                or gapfilled_fraction < masked_fraction
            ):
                errors.append(
                    "invalid_fusion_variant_fractions:"
                    f"{row.get('target', '')}/{row.get('site_id', '')}/"
                    f"{row.get('date', '')}"
                )
        except ValueError:
            errors.append(
                "invalid_fusion_variant_fractions:"
                f"{row.get('target', '')}/{row.get('site_id', '')}/"
                f"{row.get('date', '')}"
            )
        for variant in ("gapfilled", "masked"):
            output_value = row.get(f"{variant}_output_path", "")
            if not output_value:
                errors.append(f"missing_fusion_{variant}_output_path")
                continue
            output_path = Path(output_value)
            valid, reason = validate_grid_file(output_path, site, 0.001)
            if not valid:
                errors.append(
                    f"invalid_fusion_grid:{output_path}:{reason}"
                )
                continue
            errors.extend(
                audit_fusion_raster_tags(
                    output_path,
                    variant,
                    expected_wrs=target_wrs_by_site[site.site_id],
                )
            )
    return errors


def emissivity_path(config: dict, site: Site) -> Path:
    """Return the twelve monthly emissivity values that step 2.3 used for a site."""
    return (
        Path(config["paths"]["scratch_root"])
        / "prepared"
        / "fluxnet"
        / f"emissivity_{site.site_id}.csv"
    )


def audit_emissivity(config: dict, sites: list[Site]) -> list[str]:
    """Require the emissivity of all twelve months for each tower."""
    errors = []
    for site in sites:
        path = emissivity_path(config, site)
        missing = audit_nonempty_files([path])
        errors.extend(missing)
        if missing:
            continue
        rows = read_csv_rows([path])
        months = sorted(int(row["month"]) for row in rows)
        if months != list(range(1, 13)) or {row["site_id"] for row in rows} != {
            site.site_id
        }:
            errors.append(f"invalid_emissivity_months:{site.site_id}")
    return errors


def audit_index_level(
    config: dict,
    sites: list[Site],
    ndvi_source: str,
    scales: list[str],
) -> list[str]:
    """Audit index inventories and raster grids for requested scales."""
    inventory_root = (
        Path(config["paths"]["scratch_root"]) / "inventory" / "indices"
    )
    highres_variant = config["indices"]["highres_fusion_variant"]
    paths = [
        inventory_root
        / (
            f"smadi_{scale}_"
            f"{f'{highres_variant}_' if scale == 'highres' else ''}"
            f"{ndvi_source}_{site.site_id}.csv"
        )
        for scale in scales
        for site in sites
    ]
    errors = audit_nonempty_files(paths)
    rows = read_csv_rows(paths)
    errors.extend(audit_inventory_rows(rows))
    errors.extend(
        audit_required_combinations(
            rows,
            [site.site_id for site in sites],
            [ndvi_source],
            scales,
        )
    )
    errors.extend(
        audit_exact_index_dates(
            rows,
            [site.site_id for site in sites],
            [ndvi_source],
            scales,
            date.fromisoformat(
                str(config["dates"]["analysis_start"])
            ),
            date.fromisoformat(
                str(config["dates"]["analysis_end"])
            ),
        )
    )
    site_by_id = {site.site_id: site for site in sites}
    resolution_by_scale = {"moderate": 0.05, "highres": 0.001}
    for row in rows:
        expected_variant = (
            highres_variant
            if row.get("scale") == "highres"
            else "not_applicable"
        )
        if row.get("fusion_variant") != expected_variant:
            errors.append(
                f"invalid_index_fusion_variant:{inventory_key(row)}"
            )
        if (
            row.get("processing_version")
            != SMADI_PROCESSING_VERSIONS[ndvi_source]
        ):
            errors.append(
                f"invalid_index_processing_version:{inventory_key(row)}"
            )
        path_value = row.get("smadi_path")
        if row.get("status") != "computed" or not path_value:
            continue
        valid, reason = validate_grid_file(
            Path(path_value),
            site_by_id[row["site_id"]],
            resolution_by_scale[row["scale"]],
        )
        if not valid:
            errors.append(
                f"invalid_grid:{inventory_key(row)}:{reason}"
            )
    return errors


def audit_evaluation(
    config: dict,
    sites: list[Site],
    ndvi_source: str,
    site_id: str | None = None,
) -> list[str]:
    """Audit tower tables, evaluation products and figures of one site or of all sites."""
    result_root = Path(config["paths"]["result_root"])
    evaluation_root = result_root / "evaluation" / ndvi_source
    figure_label = ndvi_source
    if site_id is not None:
        evaluation_root = evaluation_root / site_id
        figure_label = f"{ndvi_source}_{site_id}"
    required = [
        result_root
        / "tower"
        / f"tower_smadi_{ndvi_source}_{site.site_id}.csv"
        for site in sites
    ]
    required.extend(
        evaluation_root / name
        for name in (
            "weekly_matched.csv",
            "metrics_by_site.csv",
            "metrics_overall.csv",
            "availability_by_site.csv",
        )
    )
    figure_root = Path(config["paths"]["figure_root"])
    required.extend(
        [
            figure_root / f"smadi_time_series_{figure_label}.png",
            figure_root / f"smadi_spatial_events_{figure_label}.png",
        ]
    )
    errors = audit_nonempty_files(required)
    metrics_path = evaluation_root / "metrics_by_site.csv"
    if metrics_path.exists():
        rows = read_csv_rows([metrics_path])
        represented = {
            (row.get("site_id"), row.get("comparison"))
            for row in rows
        }
        expected = {
            (site.site_id, comparison)
            for site in sites
            for comparison in (
                "footprint_vs_5km",
                "footprint_vs_100m",
                "5km_vs_100m",
            )
        }
        if represented != expected:
            errors.append("invalid_metrics_site_comparison_coverage")
        if len(rows) != len(expected):
            errors.append("invalid_metrics_row_count")
        for row in rows:
            try:
                sample_size = int(row.get("n", "0"))
                correlation = float(row.get("correlation", "nan"))
            except ValueError:
                errors.append("invalid_smadi_correlation_value")
                continue
            if (
                sample_size < 2
                or not np.isfinite(correlation)
                or not -1.0 <= correlation <= 1.0
            ):
                errors.append(
                    "invalid_smadi_correlation:"
                    f"{row.get('site_id', '')}/"
                    f"{row.get('comparison', '')}"
                )
    overall_path = evaluation_root / "metrics_overall.csv"
    if overall_path.exists():
        rows = read_csv_rows([overall_path])
        represented = {row.get("comparison") for row in rows}
        expected = {
            "footprint_vs_5km",
            "footprint_vs_100m",
            "5km_vs_100m",
        }
        if represented != expected or len(rows) != len(expected):
            errors.append("invalid_overall_comparison_coverage")
    for site in sites:
        tower_path = (
            result_root
            / "tower"
            / f"tower_smadi_{ndvi_source}_{site.site_id}.csv"
        )
        if not tower_path.exists():
            continue
        tower_rows = read_csv_rows([tower_path])
        analysis_start = str(config["dates"]["analysis_start"])
        analysis_end = str(config["dates"]["analysis_end"])
        analysis_rows = [
            row
            for row in tower_rows
            if analysis_start <= row.get("date", "") <= analysis_end
        ]
        invalid_netrad = [
            row
            for row in analysis_rows
            if row.get("netrad_source") != "ERA5_LAND"
            or not row.get("netrad")
        ]
        if invalid_netrad:
            errors.append(
                f"invalid_era5_netrad:{site.site_id}:"
                f"{len(invalid_netrad)}"
            )
        invalid_ndvi_source = [
            row
            for row in analysis_rows
            if row.get("ndvi_spatial_source")
            != "fused_gapfilled_100m_tower_pixel"
        ]
        if invalid_ndvi_source:
            errors.append(
                f"invalid_tower_ndvi_source:{site.site_id}:"
                f"{len(invalid_ndvi_source)}"
            )
    return errors


def file_sha256(path: Path) -> str:
    """Hash a small provenance input."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_provenance(
    config: dict,
    sites: list[Site],
    level: str,
    ndvi_source: str,
    path: Path,
) -> None:
    """Write source collections, date ranges, and key file hashes of the audited level."""
    lines = [
        f"generated_utc={datetime.now(timezone.utc).isoformat()}",
        f"ndvi_source={ndvi_source}",
        f"download_start={config['dates']['download_start']}",
        f"download_end={config['dates']['download_end']}",
        f"analysis_start={config['dates']['analysis_start']}",
        f"analysis_end={config['dates']['analysis_end']}",
        f"vci_lag_days={config['dates']['vci_lag_days']}",
    ]
    lines.extend(
        f"product_{key}={value}"
        for key, value in config["products"].items()
    )
    lines.extend(
        f"quality_policy_{key}={value}"
        for key, value in config.get("quality_policies", {}).items()
    )
    lines.append(f"sites={','.join(site.site_id for site in sites)}")
    if level != "moderate":
        for site in sites:
            wrs_path, wrs_row = target_landsat_wrs(site)
            lines.append(f"landsat_target_wrs_{site.site_id}={wrs_path:03d}/{wrs_row:03d}")
    fusion = load_fusion_config(CONFIG_PATH)
    lines.extend(
        [
            f"sg_polynomial_order={fusion['sg']['polynomial_order']}",
            f"sg_daily_window_days={fusion['sg']['daily_window_days']}",
            f"sg_daily_min_valid={fusion['sg']['daily_min_valid']}",
            (
                "sg_modis_lst_window_days="
                f"{fusion['sg']['modis_lst_window_days']}"
            ),
            (
                "sg_modis_lst_min_valid="
                f"{fusion['sg']['modis_lst_min_valid']}"
            ),
            (
                "sg_modis_ndvi_window_days="
                f"{fusion['sg']['modis_ndvi_window_days']}"
            ),
            (
                "sg_modis_ndvi_min_valid="
                f"{fusion['sg']['modis_ndvi_min_valid']}"
            ),
            (
                "sg_landsat_window_scenes="
                f"{fusion['sg']['landsat_window_scenes']}"
            ),
            (
                "sg_landsat_min_valid="
                f"{fusion['sg']['landsat_min_valid']}"
            ),
            (
                "sg_landsat_lst_window_days="
                f"{fusion['sg']['landsat_lst_window_days']}"
            ),
            (
                "sg_landsat_lst_min_valid="
                f"{fusion['sg']['landsat_lst_min_valid']}"
            ),
            (
                "sg_landsat_ndvi_window_days="
                f"{fusion['sg']['landsat_ndvi_window_days']}"
            ),
            (
                "sg_landsat_ndvi_min_valid="
                f"{fusion['sg']['landsat_ndvi_min_valid']}"
            ),
            (
                "sg_require_both_sides="
                f"{str(fusion['sg']['require_both_sides']).lower()}"
            ),
        ]
    )
    # The levels before the fusion need no ubESTARFM.
    if level in {"fusion", "highres", "evaluation"}:
        identity = ubestarfm_identity(fusion)
        lines.extend(
            [
                "fusion_engine=python",
                f"fusion_clear_fraction_min={fusion['clear_fraction_min']}",
                "fusion_output_variants=gapfilled,masked",
                (
                    "highres_smadi_fusion_variant="
                    f"{config['indices']['highres_fusion_variant']}"
                ),
                f"ubestarfm_version={identity['version']}",
                f"ubestarfm_commit={identity['commit']}",
                f"ubestarfm_repo={identity['repo']}",
            ]
        )
    sources = [CONFIG_PATH, Path(config["paths"]["site_table"])]
    if level == "evaluation":
        sources.extend(emissivity_path(config, site) for site in sites)
    for source in sources:
        if source.exists():
            lines.append(f"sha256_{source.name}={file_sha256(source)}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--level",
        choices=("moderate", "gapfill", "fusion", "highres", "evaluation"),
        required=True,
        help="moderate: 5 km index; gapfill and fusion: inputs of the 100 m index; "
        "highres: 5 km and 100 m index; evaluation: indices, tower tables, and figures",
    )
    parser.add_argument("--ndvi-source", choices=("modis", "viirs"), default="modis")
    parser.add_argument("--site-id", help="one site; without it all sites that the level applies to")
    return parser.parse_args()


def audit_level(
    config: dict,
    sites: list[Site],
    level: str,
    ndvi_source: str,
    site_id: str | None,
) -> list[str]:
    """Run the checks of one level."""
    if level == "gapfill":
        return audit_gapfill_level(config, sites, ndvi_source)
    if level == "fusion":
        return audit_fusion_level(config, sites, ndvi_source)
    if level == "moderate":
        return audit_index_level(config, sites, ndvi_source, ["moderate"])
    if level == "highres":
        return audit_index_level(config, sites, ndvi_source, ["moderate", "highres"])
    return [
        *audit_emissivity(config, sites),
        *audit_index_level(config, sites, ndvi_source, ["moderate", "highres"]),
        *audit_evaluation(config, sites, ndvi_source, site_id),
    ]


def main() -> int:
    args = parse_args()
    config = load_config(CONFIG_PATH)
    needs = {"moderate": None, "evaluation": "utc_offset_hours"}.get(args.level, "landsat_path")
    sites = select_sites(config, args.site_id, needs)
    errors = audit_level(config, sites, args.level, args.ndvi_source, args.site_id)
    result_root = Path(config["paths"]["result_root"])
    label = "_".join(filter(None, (args.level, args.ndvi_source, args.site_id)))
    audit_path = result_root / f"audit_{label}.csv"
    rows = [
        {
            "level": args.level,
            "ndvi_source": args.ndvi_source,
            "status": "failed" if errors else "passed",
            "message": message,
        }
        for message in errors or ["ok"]
    ]
    atomic_write_csv(
        rows,
        audit_path,
        ["level", "ndvi_source", "status", "message"],
    )
    write_provenance(
        config,
        sites,
        args.level,
        args.ndvi_source,
        result_root / f"provenance_{label}.txt",
    )
    for error in errors:
        print(error, file=sys.stderr)
    print(
        f"Audit {args.level}/{args.ndvi_source}: "
        f"{len(errors)} error(s); report={audit_path}"
    )
    return 1 if errors else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
