"""
Script: archives.py
Objective: Find the FLUXNET archives and the OzFlux Level 3 files, and the table inside an archive.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-05
Last updated: 2026-12-25
Inputs: Archive folders, the product table of step 1.1, and the table of the OzFlux sites.
Outputs: Paths by site ID or site name.
Usage: Import from flux_esi.pipeline and step1.1_download_fluxnet.py.
Dependencies: pandas
"""

from __future__ import annotations

from pathlib import Path
import re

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


def discover_fluxnet_archives(root: str | Path) -> dict[str, Path]:
    """Map the site ID in the name of each FLUXNET ZIP file to its path."""
    found: dict[str, Path] = {}
    for path in sorted(Path(root).rglob("*_FLUXNET_*.zip")):
        match = re.match(r"[A-Z0-9]+_([A-Z]{2}-[A-Za-z0-9]{3})_FLUXNET_", path.name)
        if match is None:
            continue
        site_id = match.group(1)
        if site_id in found:
            raise ValueError(f"Two archives of {site_id}: {found[site_id].name}, {path.name}")
        found[site_id] = path
    return found


def sub_daily_member(names: list[str]) -> str | None:
    """Return the half-hourly (HH) or hourly (HR) FLUXMET table among the names of an archive."""
    members = sorted(
        name
        for name in names
        if re.search(r"FLUXMET_H[HR]_", Path(name).name) and name.endswith(".csv")
    )
    return members[0] if members else None


def fluxnet_sites(archive_root: str | Path, site_ids: list[str]) -> pd.DataFrame:
    """Look up names and coordinates in the product table of step 1.1.

    An archive that was obtained another way has no row there and keeps its ID as its name.
    """
    sites = pd.DataFrame({"site_id": pd.Series(site_ids, dtype=str)})
    path = Path(archive_root) / "selected_products.csv"
    columns = ["site_id", "site_name", "lat", "lon"]
    if path.is_file():
        products = pd.read_csv(path, usecols=columns, dtype={"site_id": str, "site_name": str})
    else:
        products = pd.DataFrame(columns=columns)
    sites = sites.merge(products, on="site_id", how="left")
    sites["site_name"] = sites["site_name"].fillna(sites["site_id"])
    return sites
