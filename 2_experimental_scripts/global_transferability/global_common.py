#!/usr/bin/env python3
"""
Script: global_common.py
Objective: Provide shared configuration, site, grid, download, inventory, and raster-validation helpers.
Author: Yi Yu, OpenAI Codex
Created: 2026-06-20
Last updated: 2026-08-25
Inputs: Workflow YAML, site metadata CSV, HTTP URLs, and GeoTIFF files.
Outputs: Parsed configuration objects, downloaded files, inventories, and validation results.
Usage: Import from scripts under /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability.
Dependencies: numpy, pyyaml, rasterio, requests
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from datetime import date, datetime, time, timedelta, timezone
import math
import os
from pathlib import Path
import re
import time as time_module
from typing import Iterable

import numpy as np
import rasterio
from rasterio.transform import Affine
import yaml


DOWNLOAD_START = date(2015, 8, 1)
DOWNLOAD_END = date(2024, 3, 31)
ANALYSIS_START = date(2016, 1, 1)
ANALYSIS_END = date(2023, 12, 31)
APPROVED_SITE_IDS = ("CH-Oe2", "US-Mo3", "CN-Dmn")
LANDSAT_SCENE_WRS_PATTERN = re.compile(
    r"(?:^|_)(?:LC08|LC09)_(\d{3})(\d{3})(?:_|$)"
)


@dataclass(frozen=True)
class Site:
    """One authoritative transferability-test site."""

    site_id: str
    site_name: str
    lat: float
    lon: float
    min_lon: float
    min_lat: float
    max_lon: float
    max_lat: float

    @property
    def width(self) -> float:
        return round(self.max_lon - self.min_lon, 12)

    @property
    def height(self) -> float:
        return round(self.max_lat - self.min_lat, 12)

    @property
    def bounds(self) -> tuple[float, float, float, float]:
        return self.min_lon, self.min_lat, self.max_lon, self.max_lat


@dataclass(frozen=True)
class GridSpec:
    """Exact regular EPSG:4326 raster grid."""

    crs: str
    resolution: float
    width: int
    height: int
    transform: Affine

    @property
    def shape(self) -> tuple[int, int]:
        return self.height, self.width

    @classmethod
    def for_site(cls, site: Site, resolution: float) -> "GridSpec":
        width = round(site.width / resolution)
        height = round(site.height / resolution)
        if not math.isclose(
            width * resolution,
            site.width,
            rel_tol=0.0,
            abs_tol=1.0e-9,
        ):
            raise ValueError("Site width is not divisible by resolution.")
        if not math.isclose(
            height * resolution,
            site.height,
            rel_tol=0.0,
            abs_tol=1.0e-9,
        ):
            raise ValueError("Site height is not divisible by resolution.")
        return cls(
            crs="EPSG:4326",
            resolution=resolution,
            width=width,
            height=height,
            transform=Affine(
                resolution,
                0.0,
                site.min_lon,
                0.0,
                -resolution,
                site.max_lat,
            ),
        )


def load_config(path: Path) -> dict:
    """Read a non-empty workflow YAML mapping."""
    with path.open(encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    if not isinstance(config, dict) or not config:
        raise ValueError(f"Configuration is empty or invalid: {path}")
    return config


def load_sites(path: Path) -> list[Site]:
    """Read and validate the authoritative three-site CSV."""
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    sites = [
        Site(
            site_id=row["site_id"].strip(),
            site_name=row["site_name"].strip(),
            lat=float(row["location_lat"]),
            lon=float(row["location_long"]),
            min_lon=float(row["bbox_min_lon"]),
            min_lat=float(row["bbox_min_lat"]),
            max_lon=float(row["bbox_max_lon"]),
            max_lat=float(row["bbox_max_lat"]),
        )
        for row in rows
    ]
    site_ids = tuple(site.site_id for site in sites)
    if site_ids != APPROVED_SITE_IDS:
        raise ValueError(
            "Site CSV must contain the approved sites in order: "
            f"{', '.join(APPROVED_SITE_IDS)}; found {', '.join(site_ids)}."
        )
    for site in sites:
        if not math.isclose(site.width, 1.0, abs_tol=1.0e-9):
            raise ValueError(f"{site.site_id} longitude span is not 1 degree.")
        if not math.isclose(site.height, 1.0, abs_tol=1.0e-9):
            raise ValueError(f"{site.site_id} latitude span is not 1 degree.")
        if not site.min_lon < site.lon < site.max_lon:
            raise ValueError(f"{site.site_id} longitude is outside its bounds.")
        if not site.min_lat < site.lat < site.max_lat:
            raise ValueError(f"{site.site_id} latitude is outside its bounds.")
    return sites


def get_site(path: Path, site_id: str) -> Site:
    """Return one site by ID."""
    for site in load_sites(path):
        if site.site_id == site_id:
            return site
    raise ValueError(f"Unknown site ID: {site_id}")


def landsat_wrs_from_scene_id(scene_id: str) -> tuple[int, int]:
    """Parse the WRS-2 path and row from a Landsat 8/9 scene identity."""
    match = LANDSAT_SCENE_WRS_PATTERN.search(str(scene_id))
    if match is None:
        raise ValueError(
            f"Cannot parse Landsat WRS path/row from scene ID: {scene_id}"
        )
    return int(match.group(1)), int(match.group(2))


def target_landsat_wrs(
    config: dict,
    site_id: str,
) -> tuple[int, int]:
    """Return and validate the configured target WRS path/row for one site."""
    try:
        values = config["landsat"]["target_wrs"][site_id]
        wrs_path = int(values["path"])
        wrs_row = int(values["row"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(
            f"Missing or invalid landsat.target_wrs entry for {site_id}."
        ) from error
    if not 1 <= wrs_path <= 233:
        raise ValueError(
            f"Invalid Landsat WRS path for {site_id}: {wrs_path}"
        )
    if not 1 <= wrs_row <= 248:
        raise ValueError(
            f"Invalid Landsat WRS row for {site_id}: {wrs_row}"
        )
    return wrs_path, wrs_row


def landsat_scene_matches_wrs(
    scene_id: str,
    wrs_path: int,
    wrs_row: int,
) -> bool:
    """Return whether a Landsat scene belongs to an exact WRS path/row."""
    return landsat_wrs_from_scene_id(scene_id) == (
        int(wrs_path),
        int(wrs_row),
    )


def dates_for_year(year: int) -> list[date]:
    """Return one year clipped to the approved buffered period."""
    start = max(DOWNLOAD_START, date(year, 1, 1))
    end = min(DOWNLOAD_END, date(year, 12, 31))
    if start > end:
        return []
    return [
        start + timedelta(days=offset)
        for offset in range((end - start).days + 1)
    ]


def local_solar_target_utc(day: date, longitude: float) -> datetime:
    """Convert 10:00 local solar time at a longitude to UTC."""
    nominal_local = datetime.combine(
        day,
        time(hour=10),
        tzinfo=timezone.utc,
    )
    return nominal_local - timedelta(hours=longitude / 15.0)


def atomic_write_csv(
    rows: Iterable[dict],
    path: Path,
    fieldnames: list[str],
) -> None:
    """Write a CSV through a temporary file and atomic replacement."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(f"{path.suffix}.tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def stream_download(
    url: str,
    path: Path,
    retries: int = 5,
    timeout_seconds: int = 300,
) -> None:
    """Stream a URL to disk with exponential-backoff retries."""
    import requests

    path.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(retries + 1):
        try:
            with requests.get(
                url,
                stream=True,
                timeout=timeout_seconds,
            ) as response:
                response.raise_for_status()
                with path.open("wb") as handle:
                    for chunk in response.iter_content(1024 * 1024):
                        if chunk:
                            handle.write(chunk)
            return
        except Exception:
            path.unlink(missing_ok=True)
            if attempt == retries:
                raise
            time_module.sleep(2 ** (attempt + 1))


def validate_raster(
    path: Path,
    grid: GridSpec,
    bands: list[str],
    dtype: str,
    processing_version: str,
    value_range: tuple[float, float] | None,
) -> tuple[bool, str]:
    """Validate a GeoTIFF against an approved grid and metadata contract."""
    if not path.exists():
        return False, "missing"
    try:
        with rasterio.open(path) as dataset:
            if dataset.width != grid.width or dataset.height != grid.height:
                return False, f"shape={dataset.width}x{dataset.height}"
            if dataset.crs is None or dataset.crs.to_string() != grid.crs:
                return False, f"crs={dataset.crs}"
            if not dataset.transform.almost_equals(
                grid.transform,
                precision=1.0e-12,
            ):
                return False, f"transform={dataset.transform}"
            if dataset.count != len(bands):
                return False, f"band_count={dataset.count}"
            descriptions = list(dataset.descriptions)
            if descriptions != bands:
                return False, f"bands={descriptions}"
            if any(item != dtype for item in dataset.dtypes):
                return False, f"dtypes={dataset.dtypes}"
            version = dataset.tags().get("processing_version")
            if version != processing_version:
                return False, f"processing_version={version}"
            if value_range is not None:
                lower, upper = value_range
                for band_index in range(1, dataset.count + 1):
                    values = dataset.read(band_index, masked=True)
                    finite = np.asarray(values.compressed())
                    finite = finite[np.isfinite(finite)]
                    if finite.size == 0:
                        continue
                    if finite.min() < lower or finite.max() > upper:
                        return (
                            False,
                            f"value_range={finite.min()}..{finite.max()}",
                        )
    except Exception as error:
        return False, f"unreadable={error}"
    return True, "ok"
