#!/usr/bin/env python3
"""
Script: run_site.py
Objective: Run all steps of the global workflow for one site, from the downloads to the audited index.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-25
Last updated: 2026-12-25
Inputs: A row of config/sites.csv, workflow_config.yaml, the paths file, and an Earth Engine login; for the scale tower also a FLUXNET archive.
Outputs: The outputs of the steps; exit status of the first step that fails.
Usage: python pipeline/global/run_site.py --site-id US-Mo3 [--scale moderate|highres|tower] [--ndvi-source modis|viirs] [--stage download prepare ...] [--dry-run]
Dependencies: The packages of pipeline/requirements.txt; R with the packages terra and yaml from the stage index on
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "functions"))

from global_common import (  # noqa: E402
    Site,
    earth_engine_project,
    get_site,
    load_config,
    step_path,
)


CONFIG_PATH = ROOT / "workflow_config.yaml"
# Each stage runs the steps with its number, for example stage 3 the steps 3.1 and 3.2.
STAGES = ("download", "prepare", "fill", "fuse", "index", "evaluate", "audit")
# Each scale includes the ones before it.
SCALES = ("moderate", "highres", "tower")


def site_commands(
    site_id: str,
    scale: str = "moderate",
    ndvi_source: str = "modis",
    overwrite: bool = False,
    emissivity: float | None = None,
) -> dict[str, list[list[str]]]:
    """List the steps of each stage with their options, in the order of the workflow."""
    highres = scale in ("highres", "tower")
    tower = scale == "tower"
    ndvi = f"{ndvi_source}_ndvi"
    site = ["--site-id", site_id]
    source = ["--ndvi-source", ndvi_source]
    again = ["--overwrite"] if overwrite else []

    def download(product: str) -> list[str]:
        grids = [] if highres else ["--without-fusion-grid"]
        return [
            "step1.2_download_satellite_inputs.py", *site, "--product", product, *grids, *again
        ]

    def fill(series: str, resolution: str) -> list[str]:
        return [
            "step3.1_fill_temporal_gaps.py", *site, "--series", series,
            "--target-resolution", resolution, *again,
        ]

    def index(name: str) -> list[str]:
        return ["step5.1_calculate_smadi.R", *site, *source, "--scale", name, *again]

    def audit(level: str) -> list[str]:
        return ["step7.1_audit_outputs.py", *site, *source, "--level", level]

    products = ["modis_lst", ndvi, "smap"]
    stages = {
        "download": [download(product) for product in products],
        "prepare": [["step2.1_audit_raw_data.py", *site, "--products", *products]],
        "fill": [
            fill("modis_lst", "0.05"),
            fill(ndvi, "0.05"),
            ["step3.2_audit_index_inputs.py", *site, *source],
        ],
        "fuse": [],
        "index": [index("moderate")],
        "evaluate": [],
        "audit": [audit("moderate")],
    }
    if highres:
        stages["download"].append(
            ["step1.2_download_satellite_inputs.py", *site, "--product", "landsat", *again]
        )
        stages["prepare"][0].append("landsat")
        stages["prepare"] += [
            ["step2.2_audit_landsat_selection.py", *site],
            ["step2.4_prepare_landsat.py", *site, *again],
        ]
        stages["fill"] += [
            fill(series, "0.001")
            for series in ("modis_lst", ndvi, "landsat_lst", "landsat_ndvi")
        ]
        stages["fuse"] = [
            ["step4.1_fuse_lst_ndvi.py", *site, "--target", "lst", *again],
            ["step4.1_fuse_lst_ndvi.py", *site, "--target", "ndvi", *source, *again],
        ]
        stages["index"].append(index("highres"))
        stages["audit"] = [audit("fusion"), audit("highres")]
    if tower:
        stages["download"].append(
            ["step1.3_download_era5_net_radiation.py", *site, *again]
        )
        stages["prepare"][0] += ["era5_netrad", "fluxnet"]
        value = [] if emissivity is None else ["--emissivity", f"{emissivity:g}"]
        stages["prepare"].append(["step2.3_prepare_tower_data.py", *site, *value])
        stages["index"].append(index("tower"))
        stages["evaluate"] = [
            ["step6.1_evaluate_at_towers.R", *site, *source],
            ["step6.2_plot_evaluation.R", *site, *source],
        ]
        stages["audit"] = [audit("fusion"), audit("evaluation")]
    return stages


def interpreter(step: str) -> str:
    """Return the program that runs a step: this Python, or Rscript."""
    if step.endswith(".py"):
        return sys.executable
    return os.environ.get("DSMADI_RSCRIPT") or shutil.which("Rscript") or "Rscript"


def missing_requirements(config: dict, site: Site, scale: str, stages: list[str]) -> list[str]:
    """Name what the selected stages need and do not find, before hours of downloads."""
    missing = []
    if "download" in stages:
        try:
            earth_engine_project(config)
        except ValueError as error:
            missing.append(str(error))
    if {"index", "evaluate"} & set(stages) and shutil.which(interpreter("step.R")) is None:
        missing.append("Install R, or name the program Rscript in the variable DSMADI_RSCRIPT.")
    if scale in ("highres", "tower"):
        if site.landsat_path is None:
            missing.append(
                f"{site.site_id} has no Landsat path and row in the site table; step 1.1 finds them."
            )
        if {"fuse", "audit"} & set(stages):
            try:
                source = step_path(config, "ubestarfm_repo") / "python" / "src" / "ubestarfm"
                if not source.is_dir():
                    missing.append(f"paths.ubestarfm_repo is no clone of ubESTARFM: {source}")
            except ValueError as error:
                missing.append(str(error))
    if scale == "tower" and {"download", "prepare"} & set(stages):
        if site.utc_offset_hours is None:
            missing.append(
                f"{site.site_id} has no UTC offset in the site table; step 1.1 adds it with "
                "--utc-offset-hours."
            )
        archives = Path(config["paths"]["fluxnet_root"])
        if not any(archives.rglob(f"*_{site.site_id}_FLUXNET_*.zip")):
            missing.append(
                f"No FLUXNET archive of {site.site_id} below {archives}; "
                "pipeline/fluxnet/step1.1_download_fluxnet.py downloads it."
            )
    return missing


def parse_args(arguments: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run the workflow for one site of the site table. Results that exist are "
        "kept, so a run that stopped continues where it was."
    )
    parser.add_argument("--site-id", required=True)
    parser.add_argument(
        "--scale",
        choices=SCALES,
        default="moderate",
        help="moderate: SMADI at 5 km; highres: also dSMADI at 100 m; tower: also the "
        "evaluation at a flux tower",
    )
    parser.add_argument("--ndvi-source", choices=("modis", "viirs"), default="modis")
    parser.add_argument(
        "--stage",
        nargs="+",
        choices=STAGES,
        default=list(STAGES),
        metavar="STAGE",
        help=f"stages to run, by default all: {', '.join(STAGES)}",
    )
    parser.add_argument(
        "--emissivity",
        type=float,
        help="broadband emissivity of the surface at a tower without rows in "
        "config/emissivity_monthly.csv, for example 0.97",
    )
    parser.add_argument("--overwrite", action="store_true", help="calculate existing results again")
    parser.add_argument("--dry-run", action="store_true", help="print the steps without running them")
    return parser.parse_args(arguments)


def main() -> int:
    args = parse_args()
    commands = site_commands(
        args.site_id,
        args.scale,
        args.ndvi_source,
        args.overwrite,
        args.emissivity,
    )
    if not args.dry_run:
        config = load_config(CONFIG_PATH)
        site = get_site(Path(config["paths"]["site_table"]), args.site_id)
        missing = missing_requirements(config, site, args.scale, args.stage)
        if missing:
            print("\n".join(f"ERROR: {message}" for message in missing), file=sys.stderr)
            return 2
    selected = [
        (stage, command)
        for stage in STAGES
        if stage in args.stage
        for command in commands[stage]
    ]
    for number, (stage, command) in enumerate(selected, start=1):
        print(f"[{number}/{len(selected)}] {stage}: {shlex.join(command)}", flush=True)
        if args.dry_run:
            continue
        step, *options = command
        result = subprocess.run([interpreter(step), str(ROOT / step), *options])
        if result.returncode != 0:
            print(
                f"ERROR: {step} ended with status {result.returncode}. Correct the cause and "
                "start the same command again; finished results are kept.",
                file=sys.stderr,
            )
            return result.returncode
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
