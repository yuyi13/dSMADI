#!/usr/bin/env python3
"""
Script: conftest.py
Objective: Validate Australian dSMADI workflow behaviour covered by conftest.py.
Author: Yi Yu
Created: 2026-07-05
Last updated: 2026-08-25
Inputs: Workflow functions and synthetic or external test fixtures.
Outputs: Test assertions and process exit status.
Usage: pytest -q 2_experimental_scripts/au/flux_esi_pipeline/tests/conftest.py
Dependencies: Python packages and external tools documented in the script body.
"""

# Test configuration for the flux ESI pipeline.

from __future__ import annotations

import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"

if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
