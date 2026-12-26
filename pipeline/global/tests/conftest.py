#!/usr/bin/env python3
"""
Script: conftest.py
Objective: Give all tests the helper folder, a temporary paths file, and a synthetic site.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: config/paths.example.yaml and the optional environment variable UBESTARFM_REPO.
Outputs: Shared fixtures of pytest.
Usage: python -m pytest pipeline/global/tests
Dependencies: pytest, pyyaml
"""

import os
from pathlib import Path
import sys

import pytest
import yaml


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "functions"))


def write_paths_file(path: Path, **entries: str) -> Path:
    """Write the example paths file with some of its entries replaced."""
    content = yaml.safe_load(
        (ROOT / "config" / "paths.example.yaml").read_text(encoding="utf-8")
    )
    content["paths"].update(entries)
    path.write_text(yaml.safe_dump(content), encoding="utf-8")
    return path


@pytest.fixture(scope="session", autouse=True)
def session_paths_file(tmp_path_factory):
    """Name a paths file with temporary folders in DSMADI_PATHS for all tests."""
    folder = tmp_path_factory.mktemp("paths")
    entries = {
        "scratch_root": str(folder / "work"),
        "result_root": str(folder / "results"),
        "figure_root": str(folder / "figures"),
    }
    repo = os.environ.get("UBESTARFM_REPO", "")
    if repo:
        entries["ubestarfm_repo"] = repo
    with pytest.MonkeyPatch.context() as patch:
        path = write_paths_file(folder / "paths.yaml", **entries)
        patch.setenv("DSMADI_PATHS", str(path))
        yield path


@pytest.fixture
def name_paths_file(tmp_path, monkeypatch):
    """Return a function that writes a paths file for one test and names it in DSMADI_PATHS."""

    def write(**entries: str) -> Path:
        path = write_paths_file(tmp_path / "paths.yaml", **entries)
        monkeypatch.setenv("DSMADI_PATHS", str(path))
        return path

    return write


@pytest.fixture
def site():
    from global_common import Site

    return Site(
        site_id="TEST",
        site_name="Test site",
        lat=39.0,
        lon=-92.0,
        min_lon=-92.5,
        min_lat=38.5,
        max_lon=-91.5,
        max_lat=39.5,
    )
