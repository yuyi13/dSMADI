#!/usr/bin/env python3
"""
Script: step2.1_calculate_tower_esi.py
Objective: Derive actual and potential evapotranspiration and the evaporative stress index at flux towers.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-05
Last updated: 2026-12-25
Inputs: The FLUXNET archives of step 1.1 and config/settings.yaml; optionally OzFlux Level 3 files.
Outputs: Daily, rolling, and audit tables (CSV) in outputs/tower_esi/.
Usage: python pipeline/fluxnet/step2.1_calculate_tower_esi.py [--sites US-Mo3 AU-Ync] [--network fluxnet|ozflux|all]
Dependencies: numpy, pandas, pyyaml; xarray and netCDF4 for OzFlux files
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from flux_esi.pipeline import run_pipeline, summarize_outputs  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sites",
        nargs="+",
        metavar="SITE",
        help="FLUXNET site IDs, or names of OzFlux sites; without it all archives that exist",
    )
    parser.add_argument(
        "--network",
        choices=("fluxnet", "ozflux", "all"),
        default="fluxnet",
        help="files to read; ozflux needs the section ozflux in the settings",
    )
    parser.add_argument("--settings", type=Path, default=ROOT / "config" / "settings.yaml")
    parser.add_argument("--archive-root", type=Path, help="folder of the FLUXNET archives")
    parser.add_argument("--output-dir", type=Path, help="folder for the result tables")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    paths = run_pipeline(
        config_path=args.settings,
        network=args.network,
        selected_site_values=args.sites,
        archive_root=args.archive_root,
        output_dir=args.output_dir,
    )
    print(summarize_outputs(paths).to_string(index=False))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
