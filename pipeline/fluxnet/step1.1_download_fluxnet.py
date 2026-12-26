#!/usr/bin/env python3
"""
Script: step1.1_download_fluxnet.py
Objective: Find, download, and check the FLUXNET archives of any flux towers with the FLUXNET Shuttle 0.3.8.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: FLUXNET site IDs and the public catalogue of the FLUXNET Shuttle.
Outputs: outputs/archives/ with catalog/, downloads/, selected_products.csv, and inventory_fluxnet.csv.
Usage: python pipeline/fluxnet/step1.1_download_fluxnet.py --sites US-Mo3 AU-Ync [--start-year 2016 --end-year 2023] [--list-only]
Dependencies: certifi; the program fluxnet-shuttle or uv
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import zipfile

import certifi

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from flux_esi.archives import sub_daily_member  # noqa: E402


ARCHIVE_ROOT = ROOT / "outputs" / "archives"
SHUTTLE_SOURCE = "git+https://github.com/fluxnet/shuttle.git@0.3.8"
# Written to the inventory and checked by step 2.1 of pipeline/global.
PROCESSING_VERSION = "global_v1"
# Variables behind AET, PET, and ESI (step 2.1). Any variable of a group is enough; the last
# group is the net radiation, measured or built from its four components.
ESI_VARIABLES = (
    ("LE_F_MDS",),
    ("G_F_MDS",),
    ("TA_F", "TA_F_MDS"),
    ("VPD_F", "VPD_F_MDS"),
    ("PA_F", "PA"),
    ("WS_F", "WS"),
)
RADIATION_COMPONENTS = ("SW_IN_F", "SW_OUT", "LW_IN_F", "LW_OUT")
# Variables behind the SMADI at the flux footprint (step 2.3 of pipeline/global).
INDEX_VARIABLES = (
    "LW_IN_F",
    "LW_IN_F_QC",
    "LW_OUT",
    "LE_F_MDS",
    "LE_F_MDS_QC",
    "LE_CORR",
    "SWC_F_MDS_*",
)
# Columns of the catalogue that the workflow keeps. The names and addresses of the site teams
# stay in the catalogue.
PRODUCT_FIELDS = {
    "site_id": "site_id",
    "site_name": "site_name",
    "lat": "location_lat",
    "lon": "location_long",
    "igbp": "igbp",
    "data_hub": "data_hub",
    "first_year": "first_year",
    "last_year": "last_year",
    "product_name": "fluxnet_product_name",
    "product_id": "product_id",
    "citation": "product_citation",
}
INVENTORY_FIELDS = [
    "site_id",
    "product",
    "product_id",
    "citation",
    "archive_path",
    "byte_size",
    "checksum_md5",
    "source_hub",
    "first_year",
    "last_year",
    "status",
    "message",
    "missing_for_esi",
    "missing_for_index",
    "processing_version",
]


def archive_md5(path: Path) -> str:
    """Calculate an archive checksum without loading it into memory."""
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_archive_header(path: Path) -> tuple[list[str], str]:
    """Return the variables of the half-hourly or hourly table, or the reason why it is unusable."""
    if not path.exists():
        return [], "missing_archive"
    try:
        with zipfile.ZipFile(path) as bundle:
            if bundle.testzip() is not None:
                return [], "crc_failure"
            if not any("LICENSE" in Path(name).name.upper() for name in bundle.namelist()):
                return [], "missing_license"
            member = sub_daily_member(bundle.namelist())
            if member is None:
                return [], "missing_half_hourly_fluxmet"
            with bundle.open(member) as raw:
                header = raw.readline().decode("utf-8-sig").strip()
            return next(csv.reader([header])), "ok"
    except (OSError, zipfile.BadZipFile, UnicodeDecodeError, StopIteration):
        return [], "invalid_zip"


def missing_esi_variables(columns: list[str]) -> list[str]:
    """Name the variables that the ESI needs and the table lacks."""
    missing = [
        " or ".join(names)
        for names in ESI_VARIABLES
        if not any(name in columns for name in names)
    ]
    if "NETRAD" not in columns and not all(name in columns for name in RADIATION_COMPONENTS):
        missing.append("NETRAD")
    return missing


def missing_index_variables(columns: list[str]) -> list[str]:
    """Name the variables that the SMADI at the flux footprint needs and the table lacks."""
    return [
        name
        for name in INDEX_VARIABLES
        if not (
            any(re.fullmatch(r"SWC_F_MDS(_\d+)?", column) for column in columns)
            if name.endswith("*")
            else name in columns
        )
    ]


def shuttle_command() -> list[str]:
    """Return the installed FLUXNET Shuttle, or the call that lets uv fetch version 0.3.8."""
    if shutil.which("fluxnet-shuttle"):
        return ["fluxnet-shuttle", "--no-logfile"]
    uv = shutil.which("uv")
    if uv:
        return [uv, "tool", "run", "--from", SHUTTLE_SOURCE, "fluxnet-shuttle", "--no-logfile"]
    raise RuntimeError(
        "The FLUXNET Shuttle is missing. Install pipeline/requirements.txt, or the program uv."
    )


def run_shuttle(arguments: list[str]) -> None:
    """Run the Shuttle with the certificates of this Python environment."""
    subprocess.run(
        shuttle_command() + arguments,
        check=True,
        env=os.environ | {"SSL_CERT_FILE": certifi.where()},
    )


def newest_snapshot(directory: Path) -> Path:
    """Return the newest catalogue of the Shuttle."""
    snapshots = sorted(
        directory.glob("fluxnet_shuttle_snapshot_*.csv"),
        key=lambda path: path.stat().st_mtime,
    )
    if not snapshots:
        raise FileNotFoundError(f"No FLUXNET catalogue in {directory}")
    return snapshots[-1]


def select_products(
    snapshot_path: Path,
    site_ids: list[str],
    start_year: int | None = None,
    end_year: int | None = None,
) -> list[dict[str, str]]:
    """Select one product per site: the one that reaches the latest year and covers the period."""
    with snapshot_path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    selected = []
    for site_id in site_ids:
        products = [row for row in rows if row["site_id"] == site_id]
        if not products:
            raise ValueError(f"The FLUXNET catalogue has no site {site_id}.")
        covering = [
            row
            for row in products
            if (start_year is None or int(row["first_year"]) <= start_year)
            and (end_year is None or int(row["last_year"]) >= end_year)
        ]
        if not covering:
            periods = ", ".join(
                f"{row['first_year']}-{row['last_year']}" for row in products
            )
            raise ValueError(
                f"No product of {site_id} covers the requested years; available: {periods}."
            )
        newest = max(
            covering,
            key=lambda row: (int(row["last_year"]), int(row["first_year"])),
        )
        selected.append({name: newest[source] for name, source in PRODUCT_FIELDS.items()})
    return selected


def locate_archive(download_root: Path, product_name: str) -> Path:
    """Locate one downloaded archive below the download folder."""
    matches = list(download_root.rglob(product_name))
    if len(matches) != 1:
        raise FileNotFoundError(
            f"Expected one {product_name} below {download_root}; found {len(matches)}."
        )
    return matches[0]


def inventory_row(product: dict[str, str], archive: Path) -> dict[str, object]:
    """Check one archive and describe it."""
    columns, message = read_archive_header(archive)
    return {
        "site_id": product["site_id"],
        "product": "fluxnet",
        "product_id": product["product_id"],
        "citation": product["citation"],
        "archive_path": str(archive),
        "byte_size": archive.stat().st_size,
        "checksum_md5": archive_md5(archive),
        "source_hub": product["data_hub"],
        "first_year": product["first_year"],
        "last_year": product["last_year"],
        "status": "ok" if message == "ok" else "failed",
        "message": message,
        "missing_for_esi": "; ".join(missing_esi_variables(columns)) if columns else "",
        "missing_for_index": "; ".join(missing_index_variables(columns)) if columns else "",
        "processing_version": PROCESSING_VERSION,
    }


def update_table(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    """Replace the rows of the given sites in a table and keep the other sites."""
    updated = {str(row["site_id"]) for row in rows}
    kept = []
    if path.is_file():
        with path.open(newline="", encoding="utf-8-sig") as handle:
            kept = [row for row in csv.DictReader(handle) if row["site_id"] not in updated]
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(sorted([*kept, *rows], key=lambda row: str(row["site_id"])))
    os.replace(temporary, path)


def parse_args(arguments: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Find, download, and check the FLUXNET archives of the named towers. The "
        "archives are shared under CC BY 4.0; each contains its licence and citation."
    )
    parser.add_argument("--sites", nargs="+", required=True, metavar="SITE_ID")
    parser.add_argument("--start-year", type=int, help="first year that the product must cover")
    parser.add_argument("--end-year", type=int, help="last year that the product must cover")
    parser.add_argument(
        "--list-only",
        action="store_true",
        help="show the products and their years without downloading them",
    )
    parser.add_argument(
        "--snapshot-file",
        type=Path,
        help="use this catalogue instead of asking the Shuttle for a new one",
    )
    parser.add_argument("--archive-root", type=Path, default=ARCHIVE_ROOT)
    parser.add_argument("--overwrite", action="store_true", help="download existing archives again")
    return parser.parse_args(arguments)


def main() -> int:
    args = parse_args()
    catalog_root = args.archive_root / "catalog"
    download_root = args.archive_root / "downloads"
    catalog_root.mkdir(parents=True, exist_ok=True)
    download_root.mkdir(parents=True, exist_ok=True)

    snapshot_path = args.snapshot_file
    if snapshot_path is None:
        run_shuttle(["listall", "-o", str(catalog_root)])
        snapshot_path = newest_snapshot(catalog_root)
    products = select_products(
        snapshot_path,
        list(dict.fromkeys(args.sites)),
        args.start_year,
        args.end_year,
    )
    for product in products:
        print(
            f"{product['site_id']}: {product['site_name']}, "
            f"{product['first_year']}-{product['last_year']}, {product['product_name']}"
        )
    if args.list_only:
        return 0

    wanted = []
    for product in products:
        existing = list(download_root.rglob(product["product_name"]))
        if existing and args.overwrite:
            for path in existing:
                path.unlink()
        if not existing or args.overwrite:
            wanted.append(product["site_id"])
    if wanted:
        run_shuttle(
            [
                "download", "-f", str(snapshot_path), "-s", *wanted,
                "-o", str(download_root), "--quiet",
            ]
        )
    inventory = [
        inventory_row(product, locate_archive(download_root, product["product_name"]))
        for product in products
    ]
    update_table(
        args.archive_root / "selected_products.csv",
        products,
        list(PRODUCT_FIELDS),
    )
    inventory_path = args.archive_root / "inventory_fluxnet.csv"
    update_table(inventory_path, inventory, INVENTORY_FIELDS)
    for row in inventory:
        print(f"{row['site_id']}: {row['message']}")
        for purpose, name in (("ESI", "missing_for_esi"), ("tower SMADI", "missing_for_index")):
            if row[name]:
                print(f"  not in the archive, needed for the {purpose}: {row[name]}")
    print(f"Inventory: {inventory_path}")
    return 1 if any(row["status"] == "failed" for row in inventory) else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
