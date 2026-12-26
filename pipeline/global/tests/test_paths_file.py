#!/usr/bin/env python3
"""
Script: test_paths_file.py
Objective: Check that the workflow finds the paths file and stops with a clear message when it cannot use it.
Author: Yi Yu (with assistance from Claude)
Created: 2026-12-22
Last updated: 2026-12-25
Inputs: config/paths.example.yaml and temporary paths files.
Outputs: Test results of pytest.
Usage: python -m pytest pipeline/global/tests/test_paths_file.py
Dependencies: pytest, pyyaml
"""

import os
from pathlib import Path
import subprocess
import sys

import global_common
import pytest
import yaml


ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = ROOT / "workflow_config.yaml"


def test_configuration_joins_settings_tables_and_paths(tmp_path, name_paths_file):
    name_paths_file(
        scratch_root=str(tmp_path / "work"),
        result_root=str(tmp_path / "results"),
        figure_root=str(tmp_path / "figures"),
    )
    config = global_common.load_config(CONFIG_PATH)
    assert config["paths"]["scratch_root"] == str(tmp_path / "work")
    assert Path(config["paths"]["site_table"]) == ROOT / "config" / "sites.csv"
    assert config["earth_engine"]["project"] == "your-earth-engine-project"
    assert config["dates"]["vci_lag_days"] == 14


def test_default_file_is_used_without_the_variable(tmp_path, monkeypatch):
    default = tmp_path / "paths.yaml"
    monkeypatch.delenv("DSMADI_PATHS")
    monkeypatch.setattr(global_common, "PATHS_DEFAULT", default)
    with pytest.raises(FileNotFoundError, match="No paths file found. Copy"):
        global_common.locate_paths_file()
    default.write_text("paths: {}\n", encoding="utf-8")
    assert global_common.locate_paths_file() == default


def test_missing_named_file_is_reported(tmp_path, monkeypatch):
    monkeypatch.setenv("DSMADI_PATHS", str(tmp_path / "absent.yaml"))
    with pytest.raises(FileNotFoundError, match="does not exist"):
        global_common.locate_paths_file()


def test_unfilled_example_is_rejected():
    with pytest.raises(ValueError, match="paths.scratch_root still holds"):
        global_common.load_paths(ROOT / "config" / "paths.example.yaml")


def test_missing_entry_and_relative_folder_are_rejected(name_paths_file):
    folders = {"result_root": "/data/results", "figure_root": "/data/figures"}
    path = name_paths_file(scratch_root="work", **folders)
    with pytest.raises(ValueError, match="scratch_root must be an absolute"):
        global_common.load_paths(path)
    path = name_paths_file(scratch_root="", **folders)
    with pytest.raises(ValueError, match="lacks scratch_root"):
        global_common.load_paths(path)


def test_earth_engine_project_is_needed_by_the_downloads_only(name_paths_file):
    path = name_paths_file(
        scratch_root="/data/work",
        result_root="/data/results",
        figure_root="/data/figures",
    )
    config = global_common.load_config(CONFIG_PATH)
    with pytest.raises(ValueError, match="earth_engine.project"):
        global_common.earth_engine_project(config, None)
    assert global_common.earth_engine_project(config, "my-project") == "my-project"
    content = yaml.safe_load(path.read_text(encoding="utf-8"))
    content["earth_engine"]["project"] = "stored-project"
    path.write_text(yaml.safe_dump(content), encoding="utf-8")
    config = global_common.load_config(CONFIG_PATH)
    assert global_common.earth_engine_project(config, None) == "stored-project"


def test_step_prints_one_line_without_a_paths_file(tmp_path):
    result = subprocess.run(
        [sys.executable, str(ROOT / "step2.2_audit_landsat_selection.py")],
        capture_output=True,
        text=True,
        env=os.environ | {"DSMADI_PATHS": str(tmp_path / "absent.yaml")},
    )
    assert result.returncode == 2
    assert result.stderr.splitlines() == [
        "ERROR: DSMADI_PATHS names a file that does not exist: "
        f"{tmp_path / 'absent.yaml'}"
    ]
