"""
Script: archives.py
Objective: Discover local OzFlux L3 NetCDF files and scratch FLUXNET zip archives.
Author: Yi Yu, OpenAI Codex
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Archive directories and site metadata tables.
Outputs: Mappings from site names or IDs to local archive paths.
Usage: Import from flux_esi.pipeline and tests.
Dependencies: pandas
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def discover_ozflux_l3(
    root: str | Path,
    sites: pd.DataFrame,
    include_deprecated: bool = False,
) -> dict[str, list[Path]]:
    """Map OzFlux site names to L3 NetCDF files under the local archive."""
    root_path = Path(root)
    paths = sorted(root_path.rglob("*_L3.nc"))
    if not include_deprecated:
        paths = [path for path in paths if "deprecated" not in path.parts]

    site_names = [str(value) for value in sites["sitename"].dropna().tolist()]
    found: dict[str, list[Path]] = {}
    for site_name in site_names:
        matches = [
            path for path in paths
            if path.name == f"{site_name}_L3.nc" or path.name.startswith(f"{site_name}_")
        ]
        if matches:
            found[site_name] = sorted(matches)
    return found


def discover_fluxnet_zips(root: str | Path, sites: pd.DataFrame) -> dict[str, Path]:
    """Map FLUXNET site IDs to raw product zip files."""
    root_path = Path(root)
    paths = sorted(root_path.glob("*.zip"))
    site_ids = [str(value) for value in sites["site_id"].dropna().tolist()]
    found: dict[str, Path] = {}
    for site_id in site_ids:
        matches = [path for path in paths if f"_{site_id}_" in path.name]
        if matches:
            found[site_id] = matches[0]
    return found
