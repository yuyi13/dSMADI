#!/usr/bin/env python3
"""
Script: step2.2_audit_landsat_selection.py
Objective: Count the Landsat scenes selected per site and compare them with the counts recorded for the sites of the paper.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-26
Last updated: 2026-12-25
Inputs: workflow_config.yaml, the paths file, the site table, and the raw Landsat inventories of step 1.2.
Outputs: Counts on the screen; exit status 1 when a count differs or a site has no scene.
Usage: python pipeline/global/step2.2_audit_landsat_selection.py [--site-id US-Mo3]
Dependencies: numpy, pyyaml, rasterio, step2.4_prepare_landsat.py
"""

from __future__ import annotations

import argparse
from datetime import date
import importlib.util
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "functions"))

from global_common import (  # noqa: E402
    load_config,
    recorded_landsat_scenes,
    select_sites,
    target_landsat_wrs,
)


CONFIG_PATH = ROOT / "workflow_config.yaml"


def load_prepare_module():
    """Load the numbered Landsat preparation script as a Python module."""
    script = ROOT / "step2.4_prepare_landsat.py"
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


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-id", help="one site; without it all sites with a path and row")
    return parser.parse_args()


def main() -> int:
    """Count the scenes of each site and check them against the record, where one exists."""
    args = parse_args()
    config = load_config(CONFIG_PATH)
    prepare = load_prepare_module()
    scratch_root = Path(config["paths"]["scratch_root"])
    start = date.fromisoformat(str(config["dates"]["download_start"]))
    end = date.fromisoformat(str(config["dates"]["download_end"]))
    failed = 0
    for site in select_sites(config, args.site_id, needs="landsat_path"):
        wrs_path, wrs_row = target_landsat_wrs(site)
        rows = prepare.collect_raw_scene_rows(
            scratch_root / "inventory" / "raw",
            site.site_id,
            start,
            end,
        )
        selected = len(prepare.select_target_wrs_rows(rows, wrs_path, wrs_row))
        record = recorded_landsat_scenes(config, site.site_id)
        passed = selected > 0 if record is None else selected == record
        failed += not passed
        print(
            f"{'PASSED' if passed else 'FAILED'} {site.site_id}: {selected} scenes of "
            f"path and row {wrs_path:03d}/{wrs_row:03d}, "
            f"{'no record' if record is None else f'{record} on record'}",
            flush=True,
        )
    return 1 if failed else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
