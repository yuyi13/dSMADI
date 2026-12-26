#!/usr/bin/env python3
"""
Script: run_flux_esi_pipeline.py
Objective: Run tower-derived ET/PET validation products from local OzFlux and scratch FLUXNET archives.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: YAML config, OzFlux L3 NetCDF files, FLUXNET zip files, and dSMADI extraction CSVs.
Outputs: Daily, windowed, matched, correlation, and audit CSV files.
Usage: python scripts/run_flux_esi_pipeline.py --config config/flux_esi_default.yml --sources all
Dependencies: numpy, pandas, xarray, netCDF4, pyyaml
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from flux_esi.pipeline import run_pipeline, summarize_outputs


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        type=Path,
        default=ROOT / "config" / "flux_esi_default.yml",
        help="Workflow YAML configuration.",
    )
    parser.add_argument(
        "--sources",
        choices=("all", "ozflux", "fluxnet"),
        default="all",
        help="Input archives to process.",
    )
    parser.add_argument(
        "--site",
        action="append",
        default=None,
        help="Optional site name or ID filter. Can be repeated or comma-separated.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Override output directory from the config.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    paths = run_pipeline(
        config_path=args.config,
        sources=args.sources,
        selected_site_values=args.site,
        output_dir=args.output_dir,
    )
    summary = summarize_outputs(paths)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
