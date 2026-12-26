#!/usr/bin/env python3
"""
Script: test_prepare_site_table.py
Objective: Check the boxes, the choice of a Landsat path and row, and the completion of the site table.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-25
Last updated: 2026-12-25
Inputs: config/sites.csv and synthetic Landsat scenes.
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/global/tests/test_prepare_site_table.py
Dependencies: pytest and the packages of step 1.1
"""

import importlib.util
from pathlib import Path

import pytest

from global_common import load_sites, read_site_rows


ROOT = Path(__file__).resolve().parents[1]
SITE_TABLE = ROOT / "config" / "sites.csv"
SPEC = importlib.util.spec_from_file_location(
    "prepare_site_table",
    ROOT / "step1.1_prepare_site_table.py",
)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def add(rows, *options):
    return MODULE.apply_options(rows, MODULE.parse_args(list(options)))


def test_the_default_boxes_are_those_of_the_paper():
    for site in load_sites(SITE_TABLE):
        box = MODULE.default_box(site.lat, site.lon)
        assert tuple(float(box[name]) for name in MODULE.BOX_COLUMNS) == site.bounds


def test_the_path_and_row_with_the_best_cover_is_chosen():
    # A regular pair of rows, a neighbour that misses the site, and a path with a single scene.
    scenes = MODULE.summarise_scenes(
        paths=[92] * 3 + [92] * 3 + [93] * 3 + [91],
        rows=[84] * 3 + [85] * 3 + [84] * 3 + [84],
        covered=[0.8, 0.9, 0.85] + [0.5] * 3 + [0.95] * 3 + [1.0],
        inside=[1] * 6 + [0] * 3 + [1],
    )
    choice = MODULE.choose_landsat(scenes)
    assert (choice["path"], choice["row"], choice["scenes"]) == (92, 84, 3)
    assert choice["covered"] == pytest.approx(0.85)
    # Path 91 covers the whole box, and is chosen once it has at least half the scenes.
    scenes[-1]["scenes"] = 2
    assert MODULE.choose_landsat(scenes)["path"] == 91


def test_a_box_without_a_usable_scene_is_reported():
    with pytest.raises(ValueError, match="no surface temperature scene"):
        MODULE.choose_landsat([])
    outside = MODULE.summarise_scenes([92], [84], [0.4], [0])
    with pytest.raises(ValueError, match="No Landsat path and row contains the site"):
        MODULE.choose_landsat(outside)


def test_a_new_site_is_completed_and_the_others_are_kept():
    rows = read_site_rows(SITE_TABLE)
    before = [dict(row) for row in rows]
    assert add(rows, "--site-id", "Narrabri", "--lat", "-30.27", "--lon", "149.80")
    asked = []

    def find(site):
        asked.append(site.site_id)
        return {"path": 91, "row": 81, "scenes": 200, "covered": 0.9}

    notes = MODULE.complete_rows(rows, find)
    assert asked == ["Narrabri"]
    assert len(notes) == 2 and "091/081" in notes[1]
    assert rows[:-1] == before
    new = rows[-1]
    assert (new["site_name"], new["lat"], new["lon"]) == ("Narrabri", "-30.27", "149.8")
    assert [new[name] for name in MODULE.BOX_COLUMNS] == ["149.3", "-30.8", "150.3", "-29.8"]
    assert (new["landsat_path"], new["landsat_row"], new["utc_offset_hours"]) == ("91", "81", "")


def test_a_site_for_the_5_km_index_needs_no_earth_engine():
    rows = read_site_rows(SITE_TABLE)
    add(rows, "--site-id", "Narrabri", "--lat", "-30.27", "--lon", "149.80")
    assert len(MODULE.complete_rows(rows, None)) == 1
    assert rows[-1]["landsat_path"] == ""


def test_a_site_in_the_table_can_be_completed_but_not_moved():
    rows = read_site_rows(SITE_TABLE)
    add(rows, "--site-id", "US-Mo3", "--utc-offset-hours", "-5")
    changed = next(row for row in rows if row["site_id"] == "US-Mo3")
    assert changed["utc_offset_hours"] == "-5"
    with pytest.raises(ValueError, match="already in the site table"):
        add(rows, "--site-id", "US-Mo3", "--lat", "39", "--lon", "-92")


@pytest.mark.parametrize(
    ("options", "message"),
    [
        (["--lat", "1", "--lon", "2"], "Name the site"),
        (["--site-id", "New", "--lat", "1"], "needs --lat and --lon"),
        (["--site-id", "US-Mo3", "--landsat-path", "25"], "together"),
    ],
)
def test_incomplete_options_are_rejected(options, message):
    with pytest.raises(ValueError, match=message):
        add(read_site_rows(SITE_TABLE), *options)


def test_no_option_leaves_the_table_as_it_is():
    rows = read_site_rows(SITE_TABLE)
    before = [dict(row) for row in rows]
    assert not add(rows)
    assert MODULE.complete_rows(rows, lambda site: pytest.fail("no search is needed")) == []
    assert rows == before
