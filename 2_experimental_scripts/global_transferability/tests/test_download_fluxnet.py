#!/usr/bin/env python3
"""
Script: test_download_fluxnet.py
Objective: Verify FLUXNET archive validation and raw-inventory audit rules.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-20
Last updated: 2026-08-25
Inputs: Synthetic FLUXNET ZIP archives and inventory rows.
Outputs: Pytest assertions.
Usage: pytest -q /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/tests/test_download_fluxnet.py
Dependencies: pytest
"""

import csv
import importlib.util
import io
from pathlib import Path
import sys
import zipfile


ROOT = Path(__file__).resolve().parents[1]


def load_script(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def make_fluxnet_zip(
    root: Path,
    site_id: str = "US-Mo3",
    include_hh: bool = True,
    header: list[str] | None = None,
) -> Path:
    archive = root / f"AMF_{site_id}_FLUXNET_2016-2023_v1.3_r1.zip"
    header = header or ["TIMESTAMP_START", "TIMESTAMP_END"]
    with zipfile.ZipFile(archive, "w") as bundle:
        bundle.writestr(
            "DATA_POLICY_LICENSE_AND_INSTRUCTIONS.txt",
            "CC-BY-4.0",
        )
        if include_hh:
            stream = io.StringIO()
            writer = csv.writer(stream)
            writer.writerow(header)
            writer.writerow(
                ["201601010000", "201601010030"]
                + [0] * (len(header) - 2)
            )
            bundle.writestr(
                f"AMF_{site_id}_FLUXNET_FLUXMET_HH_2016-2023_"
                "v1.3_r1.csv",
                stream.getvalue(),
            )
    return archive


def required_header() -> list[str]:
    return [
        "TIMESTAMP_START",
        "TIMESTAMP_END",
        "SWC_F_MDS_1",
        "SWC_F_MDS_1_QC",
        "LW_IN_F",
        "LW_IN_F_QC",
        "LW_OUT",
        "LE_F_MDS",
        "LE_F_MDS_QC",
        "LE_CORR",
    ]


def test_archive_requires_half_hourly_fluxmet(tmp_path):
    module = load_script("download_fluxnet_missing", "02_download_fluxnet.py")
    archive = make_fluxnet_zip(tmp_path, include_hh=False)
    valid, reason = module.validate_fluxnet_archive(
        archive,
        "US-Mo3",
        2016,
        2023,
    )
    assert not valid
    assert reason == "missing_half_hourly_fluxmet"


def test_archive_requires_sm_lw_and_le(tmp_path):
    module = load_script("download_fluxnet_valid", "02_download_fluxnet.py")
    archive = make_fluxnet_zip(tmp_path, header=required_header())
    assert module.validate_fluxnet_archive(
        archive,
        "US-Mo3",
        2016,
        2023,
    )[0]


def test_archive_rejects_missing_required_variable(tmp_path):
    module = load_script("download_fluxnet_invalid", "02_download_fluxnet.py")
    header = required_header()
    header.remove("LW_OUT")
    archive = make_fluxnet_zip(tmp_path, header=header)
    valid, reason = module.validate_fluxnet_archive(
        archive,
        "US-Mo3",
        2016,
        2023,
    )
    assert not valid
    assert reason == "missing_variable:LW_OUT"


def test_raw_audit_rejects_duplicate_and_failed_rows(tmp_path):
    module = load_script("audit_raw_duplicate", "03_audit_raw.py")
    path = tmp_path / "x.tif"
    path.write_bytes(b"x")
    row = {
        "site_id": "US-Mo3",
        "product": "modis_lst",
        "date": "2020-01-01",
        "status": "ok",
        "processing_version": "global_v1",
        "moderate_path": str(path),
    }
    assert module.audit_rows([row, row.copy()]) == [
        "duplicate:modis_lst/US-Mo3/2020-01-01"
    ]
    failed = row | {"date": "2020-01-02", "status": "failed"}
    assert module.audit_rows([failed]) == [
        "failed:modis_lst/US-Mo3/2020-01-02"
    ]


def test_raw_audit_allows_missing_source_but_checks_files_and_versions(
    tmp_path,
):
    module = load_script("audit_raw_status", "03_audit_raw.py")
    missing_source = {
        "site_id": "US-Mo3",
        "product": "modis_lst",
        "date": "2020-01-01",
        "status": "missing_source",
        "processing_version": "global_v1",
    }
    assert module.audit_rows([missing_source]) == []
    missing_file = missing_source | {
        "status": "ok",
        "moderate_path": str(tmp_path / "absent.tif"),
    }
    assert module.audit_rows([missing_file]) == [
        "missing_file:modis_lst/US-Mo3/2020-01-01"
    ]
    invalid_version = missing_source | {
        "status": "ok",
        "processing_version": "old",
    }
    assert module.audit_rows([invalid_version]) == [
        "invalid_version:modis_lst/US-Mo3/2020-01-01"
    ]


def test_raw_audit_requires_one_fluxnet_archive_per_site(tmp_path):
    module = load_script("audit_raw_fluxnet", "03_audit_raw.py")
    archive = make_fluxnet_zip(tmp_path, header=required_header())
    rows = [
        {
            "site_id": "US-Mo3",
            "product": "fluxnet",
            "date": "",
            "status": "ok",
            "processing_version": "global_v1",
            "archive_path": str(archive),
        }
    ]
    errors = module.audit_fluxnet_sites(
        rows,
        ["CH-Oe2", "US-Mo3", "CN-Dmn"],
    )
    assert errors == [
        "missing_fluxnet:CH-Oe2",
        "missing_fluxnet:CN-Dmn",
    ]


def test_raw_audit_reads_gee_inventory_directory(tmp_path):
    module = load_script("audit_raw_inventory_paths", "03_audit_raw.py")
    raw_root = tmp_path / "raw"
    inventory_root = tmp_path / "inventory" / "raw"
    inventory_root.mkdir(parents=True)
    path = inventory_root / "modis_ndvi_US-Mo3_2023.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "site_id",
                "product",
                "date",
                "status",
                "processing_version",
            ],
        )
        writer.writeheader()
        writer.writerow(
            {
                "site_id": "US-Mo3",
                "product": "modis_ndvi",
                "date": "2023-06-01",
                "status": "missing_source",
                "processing_version": (
                    "native_to_wgs84_0p005_v1_to_0p001_v1"
                ),
            }
        )
    rows = module.read_inventories([raw_root, inventory_root])
    assert len(rows) == 1
    assert rows[0]["product"] == "modis_ndvi"
