#!/usr/bin/env python3
"""
Script: conftest.py
Objective: Provide shared pytest path setup and site fixtures for the global transferability workflow.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-20
Last updated: 2026-08-25
Inputs: Global workflow Python modules.
Outputs: Shared pytest fixtures.
Usage: pytest -q /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/tests
Dependencies: pytest
"""

from pathlib import Path
import sys

import pytest


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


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
