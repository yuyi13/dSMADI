#!/usr/bin/env python3
"""
Script: 14_validate_fusion_wave2.py
Objective: Validate cross-year cache reuse, dual fusion products, target-WRS provenance, reference overlap, and no-extrapolation.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-27
Last updated: 2026-08-25
Inputs: Three fixed Wave 2 pilot inventories, model manifests, raw target masks, and both fused variants.
Outputs: A fusion_wave2_pilot_audit.json result under the configured result root.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/14_validate_fusion_wave2.py
Dependencies: numpy, rasterio, pyyaml, Python standard library
"""

from __future__ import annotations

import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

import numpy as np
import rasterio

from global_common import (
    landsat_wrs_from_scene_id,
    load_config,
    target_landsat_wrs,
)


ROOT = Path(__file__).resolve().parent
CONFIG_PATH = ROOT / "workflow_config.yaml"
PROCESSING_VERSION = "python_ubestarfm_target_wrs_dual_v3"


def read_single_row(path: Path, expected_date: str) -> dict[str, str]:
    """Read exactly one pilot outcome for the requested date."""
    if not path.exists():
        raise FileNotFoundError(f"Missing pilot inventory: {path}")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = [
            row
            for row in csv.DictReader(handle)
            if row.get("date") == expected_date
        ]
    if len(rows) != 1:
        raise ValueError(
            f"Expected one {expected_date} row in {path}, found {len(rows)}."
        )
    return rows[0]


def validate_wrs(scene_ids: list[str], expected: tuple[int, int]) -> None:
    """Require every pilot reference to match the configured target WRS."""
    for scene_id in scene_ids:
        if landsat_wrs_from_scene_id(scene_id) != expected:
            raise ValueError(
                f"Unexpected pilot WRS reference: {scene_id}; expected "
                f"{expected[0]:03d}/{expected[1]:03d}."
            )


def validate_fused_outputs(
    row: dict[str, str],
    expected_wrs: tuple[int, int],
) -> None:
    """Validate paired pilot variants and their raw-target mask contract."""
    target = row.get("target")
    if target == "lst":
        lower, upper = 250.0, 350.0
        forbidden_values = (149.0,)
    elif target == "ndvi":
        lower, upper = -1.0, 1.0
        forbidden_values = ()
    else:
        raise ValueError(f"Unexpected pilot target: {target}")
    outputs = {}
    tags_by_variant = {}
    for variant in ("gapfilled", "masked"):
        output_path = Path(row[f"{variant}_output_path"])
        if not output_path.exists():
            raise FileNotFoundError(
                f"Missing pilot {variant} raster: {output_path}"
            )
        with rasterio.open(output_path) as output:
            tags = output.tags()
            values = output.read(1)
        if tags.get("processing_version") != PROCESSING_VERSION:
            raise ValueError(f"Unexpected fusion version in {output_path}.")
        if tags.get("fusion_variant") != variant:
            raise ValueError(f"Unexpected fusion variant in {output_path}.")
        if tags.get("clear_fraction_min") != "0.8":
            raise ValueError(f"Unexpected clear threshold in {output_path}.")
        validate_wrs(
            [
                tags.get("reference_scene_1", ""),
                tags.get("reference_scene_2", ""),
            ],
            expected_wrs,
        )
        finite = values[np.isfinite(values)]
        if finite.size and (
            float(finite.min()) < lower
            or float(finite.max()) > upper
            or any(np.any(finite == value) for value in forbidden_values)
        ):
            raise ValueError(f"Invalid pilot values in {output_path}.")
        outputs[variant] = values
        tags_by_variant[variant] = tags
    mask_path = Path(tags_by_variant["masked"].get("raw_target_mask", ""))
    if not mask_path.exists():
        raise FileNotFoundError(f"Missing pilot raw mask: {mask_path}")
    with rasterio.open(mask_path) as mask_source:
        mask = mask_source.read(1)
    gapfilled = outputs["gapfilled"]
    masked = outputs["masked"]
    if mask.shape != gapfilled.shape or masked.shape != gapfilled.shape:
        raise ValueError("Pilot fusion variant/mask shapes differ.")
    masked_finite = np.isfinite(masked)
    if np.any(masked_finite & (mask != 1)):
        raise ValueError("Masked pilot contains values outside its raw mask.")
    if np.any(masked_finite & ~np.isfinite(gapfilled)):
        raise ValueError("Masked pilot support exceeds gap-filled support.")
    if not np.array_equal(masked[masked_finite], gapfilled[masked_finite]):
        raise ValueError("Pilot variants differ within the raw mask.")


def validate_manifest(
    path: Path,
    expected_wrs: tuple[int, int],
    expected_cache_key: str,
) -> None:
    """Validate fixed WRS and cache identity in a pilot model manifest."""
    if not path.exists():
        raise FileNotFoundError(f"Missing pilot model manifest: {path}")
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if manifest.get("cache_key") != expected_cache_key:
        raise ValueError(f"Pilot cache key differs in {path}.")
    if manifest.get("processing_version") != PROCESSING_VERSION:
        raise ValueError(f"Unexpected pilot manifest version in {path}.")
    support = manifest.get("reference_support", {})
    if support.get("clear_fraction_min") != 0.8:
        raise ValueError(f"Unexpected pilot clear threshold in {path}.")
    if int(support.get("joint_valid_pixels", 0)) < 1:
        raise ValueError(f"Pilot manifest has no joint reference support: {path}.")
    expected_lineage = {
        "path": f"{expected_wrs[0]:03d}",
        "row": f"{expected_wrs[1]:03d}",
    }
    if manifest.get("landsat_wrs") != expected_lineage:
        raise ValueError(f"Unexpected pilot WRS lineage in {path}.")
    validate_wrs(list(manifest.get("scene_ids", [])), expected_wrs)


def run_validation() -> dict[str, object]:
    """Run all fixed Wave 2 pilot assertions."""
    config = load_config(CONFIG_PATH)
    scratch_root = Path(config["paths"]["scratch_root"])
    inventory_root = scratch_root / "inventory" / "fusion"
    us_2022 = read_single_row(
        inventory_root
        / "fusion_lst_none_US-Mo3_20221231_20221231.csv",
        "2022-12-31",
    )
    us_2023 = read_single_row(
        inventory_root
        / "fusion_lst_none_US-Mo3_20230101_20230101.csv",
        "2023-01-01",
    )
    ch_late = read_single_row(
        inventory_root
        / "fusion_ndvi_modis_CH-Oe2_20231231_20231231.csv",
        "2023-12-31",
    )
    ch_viirs = read_single_row(
        inventory_root
        / "fusion_ndvi_viirs_CH-Oe2_20161121_20161121.csv",
        "2016-11-21",
    )

    successful = {"fused", "skipped_valid"}
    if us_2022.get("status") not in successful:
        raise ValueError(f"US-Mo3 2022 pilot failed: {us_2022}")
    if us_2023.get("status") not in successful:
        raise ValueError(f"US-Mo3 2023 pilot failed: {us_2023}")
    cache_key = us_2022.get("cache_key", "")
    if not cache_key or us_2023.get("cache_key") != cache_key:
        raise ValueError("Cross-year pilots did not reuse one cache key.")
    if us_2023.get("cache_status") != "loaded":
        raise ValueError(
            "The second cross-year pilot did not load the first pilot model."
        )
    if us_2022.get("manifest_path") != us_2023.get("manifest_path"):
        raise ValueError("Cross-year pilots did not reuse one manifest.")

    us_wrs = target_landsat_wrs(config, "US-Mo3")
    validate_wrs(
        [
            us_2022["reference_scene_1"],
            us_2022["reference_scene_2"],
            us_2023["reference_scene_1"],
            us_2023["reference_scene_2"],
        ],
        us_wrs,
    )
    validate_manifest(
        Path(us_2022["manifest_path"]),
        us_wrs,
        cache_key,
    )
    validate_fused_outputs(us_2022, us_wrs)
    validate_fused_outputs(us_2023, us_wrs)

    if ch_viirs.get("status") not in successful:
        raise ValueError(f"CH-Oe2 VIIRS overlap pilot failed: {ch_viirs}")
    if int(ch_viirs.get("joint_valid_pixels", "0")) < 1:
        raise ValueError("CH-Oe2 VIIRS pilot has no joint reference support.")
    ch_wrs = target_landsat_wrs(config, "CH-Oe2")
    validate_manifest(
        Path(ch_viirs["manifest_path"]),
        ch_wrs,
        ch_viirs["cache_key"],
    )
    validate_fused_outputs(ch_viirs, ch_wrs)

    if ch_late.get("status") != "outside_reference_support":
        raise ValueError(
            "CH-Oe2 late-2023 pilot did not preserve no-extrapolation."
        )
    for field in ("gapfilled_output_path", "masked_output_path"):
        if Path(ch_late.get(field, "")).exists():
            raise ValueError(
                "CH-Oe2 outside-support pilot unexpectedly produced "
                f"{field}."
            )

    return {
        "status": "passed",
        "cross_year_site": "US-Mo3",
        "cross_year_cache_key": cache_key,
        "cross_year_second_cache_status": us_2023["cache_status"],
        "cross_year_reference_scenes": [
            us_2022["reference_scene_1"],
            us_2022["reference_scene_2"],
        ],
        "late_support_site": "CH-Oe2",
        "late_support_date": "2023-12-31",
        "late_support_status": ch_late["status"],
        "ch_viirs_overlap_date": "2016-11-21",
        "ch_viirs_joint_valid_pixels": int(
            ch_viirs["joint_valid_pixels"]
        ),
        "ch_viirs_status": ch_viirs["status"],
    }


def main() -> int:
    config = load_config(CONFIG_PATH)
    result_path = (
        Path(config["paths"]["result_root"])
        / "fusion_wave2_pilot_audit.json"
    )
    try:
        report = run_validation()
        exit_status = 0
    except (KeyError, OSError, RuntimeError, ValueError) as error:
        report = {
            "status": "failed",
            "message": str(error),
        }
        exit_status = 2
    report["generated_utc"] = datetime.now(timezone.utc).isoformat()
    result_path.parent.mkdir(parents=True, exist_ok=True)
    result_path.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(report, indent=2, sort_keys=True), flush=True)
    return exit_status


if __name__ == "__main__":
    sys.exit(main())
