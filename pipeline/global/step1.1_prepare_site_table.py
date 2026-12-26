#!/usr/bin/env python3
"""
Script: 00_validate_metadata.py
Objective: Validate and normalize the approved three-site transferability metadata.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-20
Last updated: 2026-08-25
Inputs: workflow_config.yaml and landsat9_ndvi_final_three_sites_metadata.csv.
Outputs: config/sites_normalized.csv and validation messages.
Usage: python /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/00_validate_metadata.py
Dependencies: pyyaml
"""

from pathlib import Path

from global_common import atomic_write_csv, load_config, load_sites


ROOT = Path(__file__).resolve().parent
CONFIG_PATH = ROOT / "workflow_config.yaml"


def main() -> int:
    """Validate the source registry and write a normalized site table."""
    config = load_config(CONFIG_PATH)
    source_path = Path(config["paths"]["source_site_csv"])
    output_path = Path(config["paths"]["normalized_site_csv"])
    sites = load_sites(source_path)
    fieldnames = [
        "site_id",
        "site_name",
        "lat",
        "lon",
        "min_lon",
        "min_lat",
        "max_lon",
        "max_lat",
    ]
    rows = [
        {
            "site_id": site.site_id,
            "site_name": site.site_name,
            "lat": site.lat,
            "lon": site.lon,
            "min_lon": site.min_lon,
            "min_lat": site.min_lat,
            "max_lon": site.max_lon,
            "max_lat": site.max_lat,
        }
        for site in sites
    ]
    atomic_write_csv(rows, output_path, fieldnames)
    for site in sites:
        print(
            f"validated {site.site_id}: "
            f"tower=({site.lat:.6f},{site.lon:.6f}) "
            f"bounds={site.bounds}",
            flush=True,
        )
    print(f"wrote {output_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
