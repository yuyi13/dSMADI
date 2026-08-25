#!/usr/bin/env python3
"""
Script: 12_validate_landsat_restart.py
Objective: Validate target-WRS Landsat preparation and SG gap filling on an isolated five-scene pilot.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-26
Last updated: 2026-08-25
Inputs: Existing raw Landsat archive, raw inventories, workflow configuration, and site ID.
Outputs: Isolated pilot rasters and a JSON validation report under scratch validation storage.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/12_validate_landsat_restart.py --site-id US-Mo3
Dependencies: numpy, rasterio, pyyaml, numba
"""

from __future__ import annotations

import argparse
from datetime import date
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np
import rasterio

from fusion_common import (
    atomic_write_json,
    discover_landsat_records,
    gapfill_center_raster,
    landsat_center_windows,
)
from global_common import (
    get_site,
    load_config,
    target_landsat_wrs,
)


ROOT = Path(__file__).resolve().parent
CONFIG_PATH = ROOT / "workflow_config.yaml"
PILOT_PROCESSING_VERSION = "landsat_restart_target_wrs_pilot_v2"


def load_prepare_module():
    """Load the numbered Landsat preparation script as a Python module."""
    script = ROOT / "05_prepare_landsat.py"
    spec = importlib.util.spec_from_file_location(
        "prepare_landsat_restart",
        script,
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load preparation module: {script}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def raw_fraction(row: dict) -> float:
    """Return a finite raw-inventory valid fraction for pilot ranking."""
    try:
        value = float(row.get("valid_fraction", "nan"))
    except (TypeError, ValueError):
        return 0.0
    return value if math.isfinite(value) else 0.0


def choose_pilot_window(rows: list[dict], window_size: int = 5) -> list[dict]:
    """Choose the five consecutive scenes with greatest aggregate support."""
    if len(rows) < window_size:
        raise ValueError(
            f"Need at least {window_size} target scenes; found {len(rows)}."
        )
    candidates = [
        rows[start:start + window_size]
        for start in range(len(rows) - window_size + 1)
    ]
    return max(
        candidates,
        key=lambda window: (
            min(raw_fraction(row) for row in window),
            sum(raw_fraction(row) for row in window),
            window[window_size // 2]["date"],
        ),
    )


def raster_summary(
    path: Path,
    lower: float,
    upper: float,
    forbidden_values: tuple[float, ...] = (),
) -> dict[str, float | int]:
    """Validate a raster blockwise and return finite-value diagnostics."""
    finite_count = 0
    minimum = math.inf
    maximum = -math.inf
    forbidden_count = 0
    with rasterio.open(path) as source:
        for _, window in source.block_windows(1):
            values = source.read(1, window=window, masked=True)
            finite = np.asarray(values.compressed())
            finite = finite[np.isfinite(finite)]
            if not finite.size:
                continue
            finite_count += int(finite.size)
            minimum = min(minimum, float(finite.min()))
            maximum = max(maximum, float(finite.max()))
            forbidden_count += sum(
                int(np.count_nonzero(finite == value))
                for value in forbidden_values
            )
    if finite_count == 0:
        raise ValueError(f"Pilot raster contains no finite values: {path}")
    if minimum < lower or maximum > upper:
        raise ValueError(
            f"Pilot raster range {minimum}..{maximum} is outside "
            f"{lower}..{upper}: {path}"
        )
    if forbidden_count:
        raise ValueError(
            f"Pilot raster contains {forbidden_count} forbidden fill "
            f"values: {path}"
        )
    return {
        "finite_pixels": finite_count,
        "minimum": minimum,
        "maximum": maximum,
        "forbidden_pixels": forbidden_count,
    }


def parse_args() -> argparse.Namespace:
    """Parse the pilot site and optional isolated validation root."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-id", required=True)
    parser.add_argument("--validation-root", type=Path)
    return parser.parse_args()


def main() -> int:
    """Run one isolated five-scene preparation and SG validation pilot."""
    args = parse_args()
    config = load_config(CONFIG_PATH)
    site = get_site(
        Path(config["paths"]["source_site_csv"]),
        args.site_id,
    )
    wrs_path, wrs_row = target_landsat_wrs(config, site.site_id)
    scratch_root = Path(config["paths"]["scratch_root"])
    validation_root = args.validation_root or (
        scratch_root
        / "validation"
        / "landsat_restart_v2"
        / site.site_id
    )
    prepare = load_prepare_module()
    all_rows = prepare.collect_raw_scene_rows(
        scratch_root / "inventory" / "raw",
        site.site_id,
        date.fromisoformat(str(config["dates"]["download_start"])),
        date.fromisoformat(str(config["dates"]["download_end"])),
    )
    target_rows = prepare.select_target_wrs_rows(
        all_rows,
        wrs_path,
        wrs_row,
    )
    pilot_rows = choose_pilot_window(target_rows)
    prepared_root = validation_root / "prepared" / "landsat"
    lst_range = (
        float(config["fusion"]["lst_min"]),
        float(config["fusion"]["lst_max"]),
    )
    derived_rows = []
    for row in pilot_rows:
        derived_rows.extend(
            prepare.derive_scene(
                row,
                site,
                prepared_root,
                True,
                wrs_path,
                wrs_row,
                lst_range,
            )
        )

    product_reports = {}
    for product, value_range, forbidden in (
        ("lst", lst_range, (149.0,)),
        (
            "ndvi",
            (
                float(config["fusion"]["ndvi_min"]),
                float(config["fusion"]["ndvi_max"]),
            ),
            (),
        ),
    ):
        aligned_root = (
            prepared_root / site.site_id / product / "aligned"
        )
        records = discover_landsat_records(
            aligned_root,
            product,
            site.site_id,
            wrs_path,
            wrs_row,
        )
        if len(records) != 5:
            raise ValueError(
                f"Pilot expected five {product} records; found {len(records)}."
            )
        windows = landsat_center_windows(records, half_window=2)
        if len(windows) != 1:
            raise ValueError(
                f"Pilot expected one {product} SG window; found {len(windows)}."
            )
        for record in records:
            if not prepare.valid_prepared_product(
                record.path,
                site,
                product,
                wrs_path,
                wrs_row,
            ):
                raise ValueError(
                    f"Prepared pilot validation failed: {record.path}"
                )
            raster_summary(
                record.path,
                value_range[0],
                value_range[1],
                forbidden,
            )
        center = windows[0].center
        output_root = validation_root / "gapfill" / product
        result = gapfill_center_raster(
            records=windows[0].records,
            offsets=windows[0].offsets,
            center_index=2,
            output_path=output_root / f"{product}_pilot_sg.tif",
            mask_path=output_root / f"{product}_pilot_mask.tif",
            min_valid=3,
            value_range=value_range,
            block_size=int(config["fusion"]["block_size"]),
            metadata={
                "processing_version": PILOT_PROCESSING_VERSION,
                "site_id": site.site_id,
                "series": f"landsat_{product}",
                "scene_id": center.scene_id,
                "wrs_path": f"{wrs_path:03d}",
                "wrs_row": f"{wrs_row:03d}",
            },
            band_name=product,
        )
        output_summary = raster_summary(
            result.output_path,
            value_range[0],
            value_range[1],
            forbidden,
        )
        product_reports[product] = {
            "center_date": center.date.isoformat(),
            "center_scene_id": center.scene_id,
            "filled_path": str(result.output_path),
            "mask_path": str(result.mask_path),
            "raw_valid_fraction": result.raw_valid_fraction,
            "filled_valid_fraction": result.filled_valid_fraction,
            "filled_pixels": result.filled_pixels,
            "rejected_out_of_range_pixels": (
                result.rejected_out_of_range_pixels
            ),
            "output_summary": output_summary,
        }

    report = {
        "status": "passed",
        "processing_version": PILOT_PROCESSING_VERSION,
        "site_id": site.site_id,
        "target_wrs": f"{wrs_path:03d}/{wrs_row:03d}",
        "archive_unique_scenes": len(all_rows),
        "target_scenes": len(target_rows),
        "excluded_scenes": len(all_rows) - len(target_rows),
        "pilot_scene_ids": [row["scene_id"] for row in pilot_rows],
        "products": product_reports,
    }
    report_path = validation_root / "validation_report.json"
    atomic_write_json(report, report_path)
    print(json.dumps(report, indent=2, sort_keys=True))
    print(f"PASSED: {report_path}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
