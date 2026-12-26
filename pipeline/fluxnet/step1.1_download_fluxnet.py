#!/usr/bin/env python3
"""
Script: 02_download_fluxnet.py
Objective: Discover, download, and validate the three approved FLUXNET products using Shuttle 0.3.8.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-20
Last updated: 2026-08-25
Inputs: Workflow YAML, FLUXNET Shuttle catalog, and remote FLUXNET archives.
Outputs: Snapshot, selected-products table, validated ZIP archives, and inventory CSV.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/02_download_fluxnet.py [--discover-only | --download-only --snapshot-file PATH]
Dependencies: certifi, FLUXNET Shuttle 0.3.8, Python standard library
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import zipfile

import certifi

from global_common import atomic_write_csv, load_config


ROOT = Path(__file__).resolve().parent
CONFIG_PATH = ROOT / "workflow_config.yaml"
PROCESSING_VERSION = "global_v1"
REQUIRED_EXACT = (
    "TIMESTAMP_START",
    "TIMESTAMP_END",
    "LW_IN_F",
    "LW_IN_F_QC",
    "LW_OUT",
    "LE_F_MDS",
    "LE_F_MDS_QC",
    "LE_CORR",
)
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
    "processing_version",
]


def archive_md5(path: Path) -> str:
    """Calculate an archive checksum without loading it into memory."""
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _archive_period(path: Path) -> tuple[int, int] | None:
    match = re.search(r"FLUXNET_(\d{4})-(\d{4})_", path.name)
    if match is None:
        return None
    return int(match.group(1)), int(match.group(2))


def _half_hourly_member(bundle: zipfile.ZipFile) -> str | None:
    members = [
        name
        for name in bundle.namelist()
        if "FLUXMET_HH_" in Path(name).name and name.endswith(".csv")
    ]
    return sorted(members)[0] if members else None


def validate_fluxnet_archive(
    path: Path,
    site_id: str,
    required_start: int,
    required_end: int,
) -> tuple[bool, str]:
    """Validate CRC, license, period, site, half-hourly data, and variables."""
    if not path.exists():
        return False, "missing_archive"
    if site_id not in path.name:
        return False, "site_id_mismatch"
    period = _archive_period(path)
    if period is None:
        return False, "unparseable_period"
    if period[0] > required_start or period[1] < required_end:
        return False, "insufficient_period"
    try:
        with zipfile.ZipFile(path) as bundle:
            if bundle.testzip() is not None:
                return False, "crc_failure"
            if not any(
                "LICENSE" in Path(name).name.upper()
                for name in bundle.namelist()
            ):
                return False, "missing_license"
            member = _half_hourly_member(bundle)
            if member is None:
                return False, "missing_half_hourly_fluxmet"
            with bundle.open(member) as raw:
                header = raw.readline().decode("utf-8-sig").strip()
            columns = next(csv.reader([header]))
    except (OSError, zipfile.BadZipFile, UnicodeDecodeError):
        return False, "invalid_zip"
    for variable in REQUIRED_EXACT:
        if variable not in columns:
            return False, f"missing_variable:{variable}"
    if not any(
        re.fullmatch(r"SWC_F_MDS(?:_\d+)?", variable)
        for variable in columns
    ):
        return False, "missing_variable:SWC_F_MDS"
    return True, "ok"


def shuttle_command(config: dict) -> list[str]:
    """Build the pinned FLUXNET Shuttle command prefix."""
    return [
        config["paths"]["uv"],
        "tool",
        "run",
        "--from",
        "git+https://github.com/fluxnet/shuttle.git@0.3.8",
        "fluxnet-shuttle",
        "--no-logfile",
    ]


def run_shuttle(arguments: list[str], config: dict) -> None:
    """Run Shuttle with the active Python environment's CA bundle."""
    environment = os.environ.copy()
    environment["SSL_CERT_FILE"] = certifi.where()
    subprocess.run(
        shuttle_command(config) + arguments,
        check=True,
        env=environment,
    )


def newest_snapshot(directory: Path) -> Path:
    """Return the newest Shuttle snapshot."""
    snapshots = sorted(
        directory.glob("fluxnet_shuttle_snapshot_*.csv"),
        key=lambda path: path.stat().st_mtime,
    )
    if not snapshots:
        raise FileNotFoundError(f"No Shuttle snapshot in {directory}")
    return snapshots[-1]


def select_catalog_rows(
    snapshot_path: Path,
    site_ids: list[str],
    required_start: int,
    required_end: int,
) -> list[dict]:
    """Select one overlapping product for each approved site."""
    with snapshot_path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    selected = []
    for site_id in site_ids:
        candidates = [
            row
            for row in rows
            if row["site_id"] == site_id
            and int(row["first_year"]) <= required_start
            and int(row["last_year"]) >= required_end
        ]
        if not candidates:
            raise ValueError(
                f"No FLUXNET product spans {required_start}-{required_end} "
                f"for {site_id}."
            )
        candidates.sort(
            key=lambda row: (
                int(row["last_year"]),
                int(row["first_year"]),
            ),
            reverse=True,
        )
        selected.append(candidates[0])
    return selected


def locate_archive(download_root: Path, product_name: str) -> Path:
    """Locate one Shuttle-downloaded archive below its output directory."""
    matches = list(download_root.rglob(product_name))
    if len(matches) != 1:
        raise FileNotFoundError(
            f"Expected one {product_name}; found {len(matches)}."
        )
    return matches[0]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--discover-only", action="store_true")
    mode.add_argument("--download-only", action="store_true")
    parser.add_argument("--snapshot-file", type=Path)
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    config = load_config(CONFIG_PATH)
    scratch_root = Path(config["paths"]["scratch_root"])
    raw_root = scratch_root / "raw" / "fluxnet"
    catalog_root = raw_root / "catalog"
    download_root = raw_root / "downloads"
    catalog_root.mkdir(parents=True, exist_ok=True)
    download_root.mkdir(parents=True, exist_ok=True)

    if args.download_only:
        if args.snapshot_file is None:
            raise ValueError("--download-only requires --snapshot-file.")
        snapshot_path = args.snapshot_file
    else:
        run_shuttle(["listall", "-o", str(catalog_root)], config)
        snapshot_path = newest_snapshot(catalog_root)

    site_ids = list(config["fluxnet"]["site_ids"])
    selected = select_catalog_rows(snapshot_path, site_ids, 2016, 2023)
    selected_path = raw_root / "selected_products.csv"
    atomic_write_csv(
        selected,
        selected_path,
        list(selected[0]),
    )
    print(f"Selected products: {selected_path}")
    if args.discover_only:
        for row in selected:
            print(
                f"{row['site_id']}: {row['fluxnet_product_name']} "
                f"({row['first_year']}-{row['last_year']})"
            )
        return 0

    if args.overwrite:
        for row in selected:
            for path in download_root.rglob(row["fluxnet_product_name"]):
                path.unlink()
    run_shuttle(
        [
            "download",
            "-f",
            str(snapshot_path),
            "-s",
            *site_ids,
            "-o",
            str(download_root),
            "--quiet",
        ],
        config,
    )

    inventory = []
    failures = 0
    for row in selected:
        archive = locate_archive(
            download_root,
            row["fluxnet_product_name"],
        )
        valid, reason = validate_fluxnet_archive(
            archive,
            row["site_id"],
            2016,
            2023,
        )
        failures += int(not valid)
        inventory.append(
            {
                "site_id": row["site_id"],
                "product": "fluxnet",
                "product_id": row["product_id"],
                "citation": row["product_citation"],
                "archive_path": str(archive),
                "byte_size": archive.stat().st_size,
                "checksum_md5": archive_md5(archive),
                "source_hub": row["data_hub"],
                "first_year": row["first_year"],
                "last_year": row["last_year"],
                "status": "ok" if valid else "failed",
                "message": reason,
                "processing_version": PROCESSING_VERSION,
            }
        )
    inventory_path = raw_root / "inventory_fluxnet.csv"
    atomic_write_csv(inventory, inventory_path, INVENTORY_FIELDS)
    print(f"Inventory: {inventory_path}")
    return 1 if failures else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
