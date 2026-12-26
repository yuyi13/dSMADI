#!/usr/bin/env python3
"""
Script: test_archives.py
Objective: Check that the archives of a site, their tables, and the site names are found.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-07-05
Last updated: 2026-12-25
Inputs: Temporary placeholder files.
Outputs: Test results.
Usage: python -m pytest pipeline/fluxnet/tests/test_archives.py
Dependencies: pandas, pytest
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from flux_esi.archives import (
    discover_fluxnet_archives,
    discover_ozflux_l3,
    fluxnet_sites,
    sub_daily_member,
)


def test_discover_ozflux_l3_includes_nested_gatum_files(tmp_path: Path) -> None:
    (tmp_path / "Yanco_L3.nc").write_text("placeholder")
    nested = tmp_path / "GatumPasture"
    nested.mkdir()
    (nested / "GatumPasture_2019_L3.nc").write_text("placeholder")
    (nested / "deprecated").mkdir()
    (nested / "deprecated" / "GatumPasture_2016_L3.nc").write_text("placeholder")

    sites = pd.DataFrame({"sitename": ["Yanco", "GatumPasture", "MissingSite"]})
    found = discover_ozflux_l3(tmp_path, sites, include_deprecated=False)

    assert set(found) == {"Yanco", "GatumPasture"}
    assert found["Yanco"] == [tmp_path / "Yanco_L3.nc"]
    assert found["GatumPasture"] == [nested / "GatumPasture_2019_L3.nc"]


def test_fluxnet_archives_are_found_by_the_site_id_in_their_name(tmp_path: Path) -> None:
    (tmp_path / "AMF_US-Mo3_FLUXNET_2016-2023_v1.3_r1.zip").write_text("placeholder")
    nested = tmp_path / "ICOS"
    nested.mkdir()
    (nested / "EUF_CH-Oe2_FLUXNET_2004-2024_v1.3_r1.zip").write_text("placeholder")
    (tmp_path / "AMF_US-Mo3_BASE-BADM_5-5.zip").write_text("placeholder")

    found = discover_fluxnet_archives(tmp_path)

    assert {site_id: path.name for site_id, path in found.items()} == {
        "CH-Oe2": "EUF_CH-Oe2_FLUXNET_2004-2024_v1.3_r1.zip",
        "US-Mo3": "AMF_US-Mo3_FLUXNET_2016-2023_v1.3_r1.zip",
    }


def test_two_archives_of_one_site_are_rejected(tmp_path: Path) -> None:
    for version in ("v1.2_r1", "v1.3_r1"):
        (tmp_path / f"AMF_US-Mo3_FLUXNET_2016-2023_{version}.zip").write_text("placeholder")
    with pytest.raises(ValueError, match="Two archives of US-Mo3"):
        discover_fluxnet_archives(tmp_path)


def test_the_sub_daily_table_is_half_hourly_or_hourly() -> None:
    daily = "AMF_US-Ha1_FLUXNET_FLUXMET_DD_1991-2025_v1.3_r1.csv"
    hourly = "AMF_US-Ha1_FLUXNET_FLUXMET_HR_1991-2025_v1.3_r1.csv"
    half_hourly = "AMF_US-Mo3_FLUXNET_FLUXMET_HH_2016-2023_v1.3_r1.csv"
    assert sub_daily_member([daily, hourly]) == hourly
    assert sub_daily_member([daily, half_hourly]) == half_hourly
    assert sub_daily_member([daily]) is None


def test_site_names_come_from_the_product_table(tmp_path: Path) -> None:
    (tmp_path / "selected_products.csv").write_text(
        "site_id,site_name,lat,lon,igbp\nAU-Ync,Yanco,-34.9878,146.2908,GRA\n"
    )
    sites = fluxnet_sites(tmp_path, ["AU-Ync", "US-Mo3"]).set_index("site_id")
    assert sites.loc["AU-Ync", "site_name"] == "Yanco"
    assert sites.loc["AU-Ync", "lat"] == pytest.approx(-34.9878)
    assert sites.loc["US-Mo3", "site_name"] == "US-Mo3"
