#!/usr/bin/env python3
"""
Script: 13_audit_landsat_selection.py
Objective: Verify exact target-WRS scene selection counts against the existing downloaded Landsat archive.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-26
Last updated: 2026-08-25
Inputs: Workflow configuration and raw Landsat inventory CSV files.
Outputs: Selection-count diagnostics on standard output and a nonzero status on mismatch.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/13_audit_landsat_selection.py
Dependencies: rasterio, numpy, pyyaml
"""

from __future__ import annotations

from datetime import date
import importlib.util
from pathlib import Path
import sys

from global_common import (
    load_config,
    target_landsat_wrs,
)


ROOT = Path(__file__).resolve().parent
CONFIG_PATH = ROOT / "workflow_config.yaml"


def load_prepare_module():
    """Load the numbered Landsat preparation script as a Python module."""
    script = ROOT / "05_prepare_landsat.py"
    spec = importlib.util.spec_from_file_location(
        "prepare_landsat_selection_audit",
        script,
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load preparation module: {script}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def main() -> int:
    """Check all three exact archive-selection contracts."""
    config = load_config(CONFIG_PATH)
    prepare = load_prepare_module()
    scratch_root = Path(config["paths"]["scratch_root"])
    start = date.fromisoformat(str(config["dates"]["download_start"]))
    end = date.fromisoformat(str(config["dates"]["download_end"]))
    failed = 0
    total_selected = 0
    total_excluded = 0
    for site_id in config["fluxnet"]["site_ids"]:
        wrs_path, wrs_row = target_landsat_wrs(config, site_id)
        all_rows = prepare.collect_raw_scene_rows(
            scratch_root / "inventory" / "raw",
            site_id,
            start,
            end,
        )
        selected = prepare.select_target_wrs_rows(
            all_rows,
            wrs_path,
            wrs_row,
        )
        observed = {
            "total": len(all_rows),
            "selected": len(selected),
            "excluded": len(all_rows) - len(selected),
        }
        expected = {
            key: int(value)
            for key, value in config["landsat"][
                "archive_selection_expectations"
            ][site_id].items()
        }
        status = "passed" if observed == expected else "failed"
        failed += status == "failed"
        total_selected += observed["selected"]
        total_excluded += observed["excluded"]
        print(
            f"{status.upper()} site={site_id} target_wrs="
            f"{wrs_path:03d}/{wrs_row:03d} "
            f"total={observed['total']} selected={observed['selected']} "
            f"excluded={observed['excluded']} expected={expected}",
            flush=True,
        )
    print(
        f"TOTAL selected={total_selected} excluded={total_excluded} "
        f"failed_sites={failed}",
        flush=True,
    )
    return 1 if failed else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
