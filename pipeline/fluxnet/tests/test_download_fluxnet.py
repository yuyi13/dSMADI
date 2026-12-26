#!/usr/bin/env python3
"""
Script: test_download_fluxnet.py
Objective: Check the choice of FLUXNET products and the checks of the archives without a download.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: A synthetic catalogue and synthetic archives.
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/fluxnet/tests/test_download_fluxnet.py
Dependencies: pytest and the packages of step 1.1
"""

from __future__ import annotations

import csv
import sys

import pytest


CATALOGUE = [
    # site_id, first year, last year, product name
    ("US-Mo3", 2016, 2023, "AMF_US-Mo3_FLUXNET_2016-2023_v1.3_r1.zip"),
    ("AU-Ync", 2012, 2025, "TERN_AU-Ync_FLUXNET_2012-2025_v1.3_r1.zip"),
    ("CH-Oe2", 2004, 2020, "EUF_CH-Oe2_FLUXNET_2004-2020_v1.2_r1.zip"),
    ("CH-Oe2", 2004, 2024, "EUF_CH-Oe2_FLUXNET_2004-2024_v1.3_r1.zip"),
]


@pytest.fixture
def snapshot(tmp_path):
    path = tmp_path / "fluxnet_shuttle_snapshot_20260101T000000.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "data_hub", "site_id", "site_name", "location_lat", "location_long", "igbp",
                "team_member_email", "first_year", "last_year", "fluxnet_product_name",
                "product_citation", "product_id",
            ],
        )
        writer.writeheader()
        for site_id, first_year, last_year, name in CATALOGUE:
            writer.writerow(
                {
                    "data_hub": "hub",
                    "site_id": site_id,
                    "site_name": f"Site {site_id}",
                    "location_lat": 1.0,
                    "location_long": 2.0,
                    "igbp": "CRO",
                    "team_member_email": "team@example.org",
                    "first_year": first_year,
                    "last_year": last_year,
                    "fluxnet_product_name": name,
                    "product_citation": "Citation",
                    "product_id": "doi",
                }
            )
    return path


def test_the_product_with_the_latest_year_is_chosen(download_step, snapshot):
    products = download_step.select_products(snapshot, ["CH-Oe2", "AU-Ync"])
    assert [product["product_name"] for product in products] == [
        "EUF_CH-Oe2_FLUXNET_2004-2024_v1.3_r1.zip",
        "TERN_AU-Ync_FLUXNET_2012-2025_v1.3_r1.zip",
    ]
    assert "team_member_email" not in products[0]


def test_a_period_and_a_site_that_are_absent_are_reported(download_step, snapshot):
    assert download_step.select_products(snapshot, ["US-Mo3"], 2016, 2023)
    with pytest.raises(ValueError, match="US-Mo3 covers the requested years; available: 2016-2023"):
        download_step.select_products(snapshot, ["US-Mo3"], 2015, 2023)
    with pytest.raises(ValueError, match="no site XX-Abc"):
        download_step.select_products(snapshot, ["XX-Abc"])


def test_an_archive_needs_a_licence_and_a_sub_daily_table(download_step, write_archive, tmp_path):
    columns, message = download_step.read_archive_header(write_archive(tmp_path / "good"))
    assert message == "ok"
    assert "LE_F_MDS" in columns
    path = write_archive(tmp_path / "hourly", resolution="HR")
    assert download_step.read_archive_header(path)[1] == "ok"
    path = write_archive(tmp_path / "daily", resolution=None)
    assert download_step.read_archive_header(path) == ([], "missing_half_hourly_fluxmet")
    path = write_archive(tmp_path / "unlicensed", license_file=False)
    assert download_step.read_archive_header(path) == ([], "missing_license")
    broken = tmp_path / "broken.zip"
    broken.write_bytes(b"not a zip file")
    assert download_step.read_archive_header(broken) == ([], "invalid_zip")
    assert download_step.read_archive_header(tmp_path / "none.zip") == ([], "missing_archive")


def test_missing_variables_are_named_for_each_purpose(download_step):
    columns = [
        "LE_F_MDS", "LE_F_MDS_QC", "G_F_MDS", "TA_F_MDS", "VPD_F", "PA", "WS_F",
        "SW_IN_F", "SW_OUT", "LW_IN_F", "LW_IN_F_QC", "LW_OUT", "LE_CORR", "SWC_F_MDS_1",
    ]
    assert download_step.missing_esi_variables(columns) == []
    assert download_step.missing_index_variables(columns) == []
    reduced = [name for name in columns if name not in {"LW_OUT", "G_F_MDS", "SWC_F_MDS_1"}]
    assert download_step.missing_esi_variables(reduced) == ["G_F_MDS", "NETRAD"]
    assert download_step.missing_index_variables(reduced) == ["LW_OUT", "SWC_F_MDS_*"]


def test_a_run_adds_its_sites_to_the_tables(
    download_step,
    snapshot,
    write_archive,
    tmp_path,
    monkeypatch,
):
    root = tmp_path / "archives"
    calls = []

    def fake_shuttle(arguments):
        calls.append(arguments)
        for site_id in arguments[arguments.index("-s") + 1:arguments.index("-o")]:
            path = write_archive(root / "downloads", site_id=site_id)
            for listed, _, _, name in CATALOGUE:
                if listed == site_id:
                    final = path.with_name(name)
            path.rename(final)

    monkeypatch.setattr(download_step, "run_shuttle", fake_shuttle)

    def run(*options):
        monkeypatch.setattr(
            sys,
            "argv",
            ["step", "--snapshot-file", str(snapshot), "--archive-root", str(root), *options],
        )
        return download_step.main()

    assert run("--sites", "US-Mo3", "--list-only") == 0
    assert calls == []
    assert run("--sites", "US-Mo3") == 0
    assert run("--sites", "AU-Ync", "US-Mo3") == 0
    # The archive of the first run is kept, so only the new site is downloaded.
    assert [call[call.index("-s") + 1:call.index("-o")] for call in calls] == [
        ["US-Mo3"],
        ["AU-Ync"],
    ]
    with (root / "inventory_fluxnet.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["site_id"] for row in rows] == ["AU-Ync", "US-Mo3"]
    assert {row["status"] for row in rows} == {"ok"}
    assert {row["missing_for_esi"] + row["missing_for_index"] for row in rows} == {""}


def test_the_shuttle_is_installed_or_fetched_with_uv(download_step, monkeypatch):
    programs = {"uv": "/programs/uv"}
    monkeypatch.setattr(download_step.shutil, "which", programs.get)
    assert download_step.shuttle_command()[:4] == ["/programs/uv", "tool", "run", "--from"]
    programs["fluxnet-shuttle"] = "/programs/fluxnet-shuttle"
    assert download_step.shuttle_command() == ["fluxnet-shuttle", "--no-logfile"]
    programs.clear()
    with pytest.raises(RuntimeError, match="FLUXNET Shuttle is missing"):
        download_step.shuttle_command()
