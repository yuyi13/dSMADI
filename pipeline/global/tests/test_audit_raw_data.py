#!/usr/bin/env python3
"""
Script: test_audit_raw_data.py
Objective: Check the rules of the raw-data audit.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: Synthetic inventory rows and files.
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/global/tests/test_audit_raw_data.py
Dependencies: pytest and the packages of step 2.1
"""

import csv
from datetime import date
import importlib.util
from pathlib import Path
import sys

import pytest


SCRIPT = Path(__file__).resolve().parents[1] / "step2.1_audit_raw_data.py"
SPEC = importlib.util.spec_from_file_location("audit_raw_data", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def write_rows(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


@pytest.fixture
def row(tmp_path) -> dict:
    path = tmp_path / "x.tif"
    path.write_bytes(b"x")
    return {
        "site_id": "US-Mo3",
        "product": "modis_lst",
        "date": "2020-01-01",
        "status": "ok",
        "processing_version": "global_v1",
        "moderate_path": str(path),
    }


def test_duplicate_and_failed_rows_are_rejected(row):
    assert MODULE.audit_rows([row, row.copy()]) == [
        "duplicate:modis_lst/US-Mo3/2020-01-01"
    ]
    failed = row | {"date": "2020-01-02", "status": "failed"}
    assert MODULE.audit_rows([failed]) == ["failed:modis_lst/US-Mo3/2020-01-02"]


def test_a_day_without_an_image_passes_but_files_and_versions_are_checked(row, tmp_path):
    assert MODULE.audit_rows([row | {"status": "missing_source", "moderate_path": ""}]) == []
    absent = row | {"moderate_path": str(tmp_path / "absent.tif")}
    assert MODULE.audit_rows([absent]) == ["missing_file:modis_lst/US-Mo3/2020-01-01"]
    old = row | {"processing_version": "old"}
    assert MODULE.audit_rows([old]) == ["invalid_version:modis_lst/US-Mo3/2020-01-01"]


def test_the_fusion_grid_can_follow_in_a_later_run(row, tmp_path):
    fusion = tmp_path / "fusion.tif"
    fusion.write_bytes(b"x")
    first = row | {"fusion_path": ""}
    rows, errors = MODULE.deduplicate_inventory_rows([first, row | {"fusion_path": str(fusion)}])
    assert errors == []
    assert [item["fusion_path"] for item in rows] == [str(fusion)]


def test_each_tower_needs_one_archive_with_the_variables_of_the_index(tmp_path):
    archive = tmp_path / "archive.zip"
    archive.write_bytes(b"x")
    rows = [
        {
            "site_id": "US-Mo3",
            "product": "fluxnet",
            "status": "ok",
            "archive_path": str(archive),
            "missing_for_index": "",
        }
    ]
    assert MODULE.audit_fluxnet_sites(rows, ["CH-Oe2", "US-Mo3"]) == ["missing_fluxnet:CH-Oe2"]
    rows[0]["missing_for_index"] = "SWC_F_MDS_*"
    assert MODULE.audit_fluxnet_sites(rows, ["US-Mo3"]) == ["fluxnet_lacks:US-Mo3:SWC_F_MDS_*"]


def test_every_day_of_the_period_needs_a_row(row):
    errors = MODULE.audit_full_coverage(
        [row], ["modis_lst", "landsat"], ["US-Mo3"], date(2020, 1, 1), date(2020, 1, 3)
    )
    assert errors == ["incomplete:modis_lst/US-Mo3:2"]


def test_the_check_of_one_site_leaves_out_the_others(
    row,
    tmp_path,
    name_paths_file,
    monkeypatch,
    capsys,
):
    name_paths_file(
        scratch_root=str(tmp_path / "work"),
        result_root=str(tmp_path / "results"),
        figure_root=str(tmp_path / "figures"),
    )
    inventory = tmp_path / "work" / "inventory" / "raw"
    write_rows(inventory / "modis_lst_US-Mo3_2020.csv", [row])
    write_rows(inventory / "modis_lst_CH-Oe2_2020.csv", [row | {"site_id": "CH-Oe2", "status": "failed"}])

    def run(*options):
        monkeypatch.setattr(sys, "argv", ["step", "--products", "modis_lst", *options])
        return MODULE.main()

    assert run("--site-id", "US-Mo3", "--partial") == 0
    assert (tmp_path / "work" / "inventory" / "raw_inventory_US-Mo3.csv").is_file()
    assert run("--site-id", "CH-Oe2", "--partial") == 1
    assert "failed:modis_lst/CH-Oe2/2020-01-01" in capsys.readouterr().err
    assert run("--site-id", "US-Mo3") == 1
    assert "incomplete:modis_lst/US-Mo3:3165" in capsys.readouterr().err
