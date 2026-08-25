#!/usr/bin/env python3
"""
Script: test_archives.py
Objective: Validate Australian dSMADI workflow behaviour covered by test_archives.py.
Author: Yi Yu
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Workflow functions and synthetic or external test fixtures.
Outputs: Test assertions and process exit status.
Usage: pytest -q 2_experimental_scripts/au/flux_esi_pipeline/tests/test_archives.py
Dependencies: Python packages and external tools documented in the script body.
"""

# Unit tests for local archive discovery.

from __future__ import annotations

from pathlib import Path

import pandas as pd

from flux_esi.archives import discover_fluxnet_zips, discover_ozflux_l3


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


def test_discover_fluxnet_zips_by_site_id(tmp_path: Path) -> None:
    (tmp_path / "AMF_US-Mo3_FLUXNET_2016-2023_v1.3_r1.zip").write_text("placeholder")
    (tmp_path / "CNF_CN-Dmn_FLUXNET_2012-2024_v1.3_r1.zip").write_text("placeholder")

    sites = pd.DataFrame({"site_id": ["US-Mo3", "CN-Dmn", "CH-Oe2"]})
    found = discover_fluxnet_zips(tmp_path, sites)

    assert set(found) == {"US-Mo3", "CN-Dmn"}
    assert found["US-Mo3"].name.startswith("AMF_US-Mo3")
