#!/usr/bin/env python3
"""
Script: test_pipeline.py
Objective: Check step 2.1 from an archive to its tables against values calculated by hand.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-25
Last updated: 2026-12-25
Inputs: Synthetic archives with constant records.
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/fluxnet/tests/test_pipeline.py
Dependencies: numpy, pandas, pytest, pyyaml
"""

from __future__ import annotations

import math
from pathlib import Path

import pandas as pd
import pytest

from flux_esi.pipeline import load_config, run_pipeline


ROOT = Path(__file__).resolve().parents[1]
SETTINGS = ROOT / "config" / "settings.yaml"


def test_settings_run_without_an_edit():
    config = load_config(SETTINGS)
    assert Path(config["archive_root"]) == ROOT / "outputs" / "archives"
    assert Path(config["output_dir"]) == ROOT / "outputs" / "tower_esi"
    assert "/path/to" not in str(config)


def test_constant_records_give_the_expected_daily_and_window_values(write_archive, tmp_path):
    write_archive(tmp_path / "archives" / "downloads")
    paths = run_pipeline(
        SETTINGS,
        archive_root=tmp_path / "archives",
        output_dir=tmp_path / "tables",
    )
    assert sorted(path.name for path in paths.values()) == [
        "archive_read_audit.csv",
        "site_audit.csv",
        "tower_daily_flux_esi.csv",
        "tower_window_flux_esi.csv",
    ]
    daily = pd.read_csv(paths["daily"])
    assert daily["site_id"].unique().tolist() == ["US-Mo3"]
    assert len(daily) == 3

    # AET: a constant 100 W m-2 at 20 degrees Celsius over one day.
    latent_heat = (2.501 - 0.002361 * 20.0) * 1.0e6
    aet = 100.0 * 86400.0 / latent_heat
    # PET: FAO-56 Penman-Monteith with 150 W m-2 of available energy.
    saturation = 0.6108 * math.exp(17.27 * 20.0 / (20.0 + 237.3))
    slope = 4098.0 * saturation / (20.0 + 237.3) ** 2
    gamma = 0.000665 * 100.0
    available = 150.0 * 86400.0 / 1.0e6
    pet = (
        0.408 * slope * available + gamma * 900.0 / 293.0 * 2.0 * 1.0
    ) / (slope + gamma * (1.0 + 0.34 * 2.0))
    assert daily["aet_mm"].tolist() == pytest.approx([aet] * 3)
    assert daily["pet_mm"].tolist() == pytest.approx([pet] * 3)
    assert daily["esi_raw"].tolist() == pytest.approx([aet / pet] * 3)

    windows = pd.read_csv(paths["windows"])
    one_day = windows[windows["window_days"] == 1]
    assert one_day["esi_raw"].tolist() == pytest.approx([aet / pet] * 3)


def test_a_site_without_an_archive_stops_the_run(write_archive, tmp_path):
    write_archive(tmp_path / "archives" / "downloads")
    with pytest.raises(FileNotFoundError, match="No archive of AU-Ync"):
        run_pipeline(
            SETTINGS,
            selected_site_values=["US-Mo3", "AU-Ync"],
            archive_root=tmp_path / "archives",
            output_dir=tmp_path / "tables",
        )
    with pytest.raises(FileNotFoundError, match="No archive of any tower"):
        run_pipeline(SETTINGS, archive_root=tmp_path / "empty", output_dir=tmp_path / "tables")


def test_ozflux_needs_its_section_in_the_settings(tmp_path):
    with pytest.raises(ValueError, match="section ozflux"):
        run_pipeline(SETTINGS, network="ozflux", output_dir=tmp_path / "tables")
