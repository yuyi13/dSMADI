#!/usr/bin/env python3
"""
Script: global_common.py
Objective: Provide shared configuration, paths-file, site, grid, download, inventory, and raster-validation helpers.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-12-25
Inputs: workflow_config.yaml, the paths file (config/paths.yaml or the file named by DSMADI_PATHS), the site table, HTTP URLs, and GeoTIFF files.
Outputs: Parsed configuration objects, downloaded files, inventories, and validation results.
Usage: Imported by the step scripts, which add functions/ to sys.path.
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


WORKFLOW_ROOT = Path(__file__).resolve().parents[1]
PATHS_VARIABLE = "DSMADI_PATHS"
PATHS_EXAMPLE = WORKFLOW_ROOT / "config" / "paths.example.yaml"
PATHS_DEFAULT = WORKFLOW_ROOT / "config" / "paths.yaml"
# Every stage writes below one of these three folders, so they must be set. The other entries
# belong to single steps, which check them with step_path().
OUTPUT_ROOT_KEYS = ("scratch_root", "result_root", "figure_root")
PLACEHOLDER_PREFIX = "/path/to/"
# Folder where pipeline/fluxnet keeps its archives when the paths file names no other.
FLUXNET_DEFAULT = WORKFLOW_ROOT.parent / "fluxnet" / "outputs" / "archives"
SITE_COLUMNS = (
    "site_id",
    "site_name",
    "lat",
    "lon",
    "min_lon",
    "min_lat",
    "max_lon",
    "max_lat",
    "landsat_path",
    "landsat_row",
    "utc_offset_hours",
)
# The ID is part of file names that also hold a date, so it must not look like one.
SITE_ID_PATTERN = re.compile(r"^(?!.*\d{4}-?\d{2}-?\d{2})[A-Za-z][A-Za-z0-9-]*$")
LANDSAT_SCENE_WRS_PATTERN = re.compile(
    r"(?:^|_)(?:LC08|LC09)_(\d{3})(\d{3})(?:_|$)"
)


def read_yaml_mapping(path: Path) -> dict:
    """Read one YAML file that must hold a non-empty mapping."""
    with path.open(encoding="utf-8") as handle:
        content = yaml.safe_load(handle)
    if not isinstance(content, dict) or not content:
        raise ValueError(f"Configuration is empty or invalid: {path}")
    return content


# The period has one source, workflow_config.yaml. It is read here without the paths file, so
# that the helpers can be imported before a paths file exists.
_SETTINGS = read_yaml_mapping(WORKFLOW_ROOT / "workflow_config.yaml")
DOWNLOAD_START = date.fromisoformat(str(_SETTINGS["dates"]["download_start"]))
DOWNLOAD_END = date.fromisoformat(str(_SETTINGS["dates"]["download_end"]))
ANALYSIS_START = date.fromisoformat(str(_SETTINGS["dates"]["analysis_start"]))
ANALYSIS_END = date.fromisoformat(str(_SETTINGS["dates"]["analysis_end"]))


@dataclass(frozen=True)
class Site:
    """One row of the site table: a place and the box of 1 degree around it."""

    site_id: str
    site_name: str
    lat: float
    lon: float
    min_lon: float
    min_lat: float
    max_lon: float
    max_lat: float
    # Needed for the 100 m index only.
    landsat_path: int | None = None
    landsat_row: int | None = None
    # Needed for the evaluation at a flux tower only.
    utc_offset_hours: float | None = None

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


def locate_paths_file() -> Path:
    """Return the file named by DSMADI_PATHS, or config/paths.yaml."""
    named = os.environ.get(PATHS_VARIABLE, "")
    if named:
        path = Path(named)
        if not path.is_file():
            raise FileNotFoundError(
                f"{PATHS_VARIABLE} names a file that does not exist: {path}"
            )
        return path
    if not PATHS_DEFAULT.is_file():
        raise FileNotFoundError(
            f"No paths file found. Copy {PATHS_EXAMPLE} to {PATHS_DEFAULT} "
            "and fill it in, or name a paths file in the environment "
            f"variable {PATHS_VARIABLE}."
        )
    return PATHS_DEFAULT


def load_paths(path: Path) -> dict:
    """Read the storage roots, the Earth Engine project, and the entries of single steps."""
    content = read_yaml_mapping(path)
    paths = content.get("paths")
    earth_engine = content.get("earth_engine")
    if not isinstance(paths, dict):
        raise ValueError(f"Paths file lacks the block 'paths': {path}")
    if not isinstance(earth_engine, dict) or not earth_engine.get("project"):
        raise ValueError(f"Paths file lacks earth_engine.project: {path}")
    missing = [key for key in OUTPUT_ROOT_KEYS if not paths.get(key)]
    if missing:
        raise ValueError(
            f"Paths file lacks {', '.join(missing)}: {path}. "
            f"Compare it with {PATHS_EXAMPLE}."
        )
    for key in OUTPUT_ROOT_KEYS:
        value = str(paths[key])
        if value.startswith(PLACEHOLDER_PREFIX):
            raise ValueError(
                f"paths.{key} still holds the placeholder {value}: {path}"
            )
        if not Path(value).is_absolute():
            raise ValueError(
                f"paths.{key} must be an absolute path, found {value}: {path}"
            )
    return {
        "paths": {key: str(value) for key, value in paths.items() if value},
        "earth_engine": {"project": str(earth_engine["project"])},
    }


def load_config(path: Path) -> dict:
    """Read the workflow YAML and add the site table and the user's paths."""
    config = read_yaml_mapping(path)
    local = load_paths(locate_paths_file())
    config["paths"] = {
        "fluxnet_root": str(FLUXNET_DEFAULT),
        **local["paths"],
        # The table is named relative to the workflow folder; an absolute path works as well.
        "site_table": str(WORKFLOW_ROOT / config["site_table"]),
    }
    config["earth_engine"] = {
        **config["earth_engine"],
        **local["earth_engine"],
    }
    return config


def step_path(config: dict, key: str) -> Path:
    """Return a path that only some steps need, or stop with a message that names it."""
    value = str(config["paths"].get(key, ""))
    if not value or value.startswith(PLACEHOLDER_PREFIX):
        raise ValueError(
            f"This step needs the entry paths.{key} in {locate_paths_file()}; "
            f"{PATHS_EXAMPLE} describes it."
        )
    return Path(value)


def earth_engine_project(config: dict, override: str | None = None) -> str:
    """Return the Google Cloud project of the option --gee-project or of the paths file."""
    project = override or config["earth_engine"]["project"]
    if project == "your-earth-engine-project":
        raise ValueError(
            "Enter your Earth Engine project as earth_engine.project in "
            f"{locate_paths_file()}, or give it with --gee-project."
        )
    return project


def read_site_rows(path: Path) -> list[dict[str, str]]:
    """Read the rows of the site table as text, with every known column present."""
    if not path.is_file():
        raise FileNotFoundError(f"The site table does not exist: {path}")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        missing = [
            name
            for name in ("site_id", "site_name", "lat", "lon")
            if name not in (reader.fieldnames or [])
        ]
        if missing:
            raise ValueError(f"The site table lacks {', '.join(missing)}: {path}")
        return [
            dict.fromkeys(SITE_COLUMNS, "")
            | {name: (value or "").strip() for name, value in row.items() if name}
            for row in reader
        ]


def _number(row: dict[str, str], name: str, required: bool) -> float | None:
    """Convert one cell of the site table; an empty cell gives None when it is optional."""
    value = row[name]
    label = row["site_id"] or "a row without an ID"
    if not value:
        if required:
            raise ValueError(
                f"{label} lacks {name} in the site table; step 1.1 completes the row."
            )
        return None
    try:
        return float(value)
    except ValueError as error:
        raise ValueError(f"{label} has an invalid {name}: {value}") from error


def site_from_row(row: dict[str, str]) -> Site:
    """Convert and check one row of the site table."""
    site_id = row["site_id"]
    if not SITE_ID_PATTERN.match(site_id):
        raise ValueError(
            f"Invalid site ID {site_id!r}: use letters, digits, and hyphens, start with a "
            "letter, and leave out dates."
        )
    landsat_path = _number(row, "landsat_path", required=False)
    landsat_row = _number(row, "landsat_row", required=False)
    if (landsat_path is None) != (landsat_row is None):
        raise ValueError(f"{site_id} needs both landsat_path and landsat_row, or neither.")
    if landsat_path is not None and not (
        landsat_path in range(1, 234) and landsat_row in range(1, 249)
    ):
        raise ValueError(
            f"{site_id} has an invalid Landsat path and row: "
            f"{row['landsat_path']}/{row['landsat_row']}"
        )
    site = Site(
        site_id=site_id,
        site_name=row["site_name"] or site_id,
        **{
            name: _number(row, name, required=True)
            for name in ("lat", "lon", "min_lon", "min_lat", "max_lon", "max_lat")
        },
        landsat_path=None if landsat_path is None else int(landsat_path),
        landsat_row=None if landsat_row is None else int(landsat_row),
        utc_offset_hours=_number(row, "utc_offset_hours", required=False),
    )
    if not math.isclose(site.width, 1.0, abs_tol=1.0e-9):
        raise ValueError(f"{site_id} longitude span is not 1 degree.")
    if not math.isclose(site.height, 1.0, abs_tol=1.0e-9):
        raise ValueError(f"{site_id} latitude span is not 1 degree.")
    if not site.min_lon < site.lon < site.max_lon:
        raise ValueError(f"{site_id} longitude is outside its bounds.")
    if not site.min_lat < site.lat < site.max_lat:
        raise ValueError(f"{site_id} latitude is outside its bounds.")
    if site.min_lon < -180 or site.max_lon > 180 or site.min_lat < -90 or site.max_lat > 90:
        raise ValueError(f"The box of {site_id} crosses the edge of the geographic grid.")
    if site.utc_offset_hours is not None and not -12 <= site.utc_offset_hours <= 14:
        raise ValueError(f"{site_id} has an invalid utc_offset_hours: {site.utc_offset_hours}")
    return site


def load_sites(path: Path) -> list[Site]:
    """Read and check all sites of the site table."""
    sites = [site_from_row(row) for row in read_site_rows(path)]
    if not sites:
        raise ValueError(f"The site table holds no site: {path}")
    site_ids = [site.site_id for site in sites]
    repeated = sorted({site_id for site_id in site_ids if site_ids.count(site_id) > 1})
    if repeated:
        raise ValueError(f"The site table repeats {', '.join(repeated)}: {path}")
    return sites


def get_site(path: Path, site_id: str) -> Site:
    """Return one site by ID."""
    sites = load_sites(path)
    for site in sites:
        if site.site_id == site_id:
            return site
    raise ValueError(
        f"Unknown site ID: {site_id}. The site table holds "
        f"{', '.join(site.site_id for site in sites)}; step 1.1 adds a site."
    )


def select_sites(config: dict, site_id: str | None, needs: str | None = None) -> list[Site]:
    """Return the site of the option --site-id, or all sites of the table without it.

    Steps for the 100 m index or for a tower name the column that they need, so that they
    leave out the sites that were added for the 5 km index only.
    """
    path = Path(config["paths"]["site_table"])
    if site_id is not None:
        return [get_site(path, site_id)]
    sites = [
        site
        for site in load_sites(path)
        if needs is None or getattr(site, needs) is not None
    ]
    if not sites:
        raise ValueError(f"No site of the site table has a value for {needs}; step 1.1 adds it.")
    return sites


def landsat_wrs_from_scene_id(scene_id: str) -> tuple[int, int]:
    """Parse the WRS-2 path and row from a Landsat 8/9 scene identity."""
    match = LANDSAT_SCENE_WRS_PATTERN.search(str(scene_id))
    if match is None:
        raise ValueError(
            f"Cannot parse Landsat WRS path/row from scene ID: {scene_id}"
        )
    return int(match.group(1)), int(match.group(2))


def target_landsat_wrs(site: Site) -> tuple[int, int]:
    """Return the Landsat path and row whose scenes are used for a site."""
    if site.landsat_path is None or site.landsat_row is None:
        raise ValueError(
            f"{site.site_id} has no Landsat path and row in the site table; "
            "step 1.1 finds them."
        )
    return site.landsat_path, site.landsat_row


def recorded_landsat_scenes(config: dict, site_id: str) -> int | None:
    """Return the number of scenes behind the paper, or None for another site or period."""
    record = config["landsat"]["record"]
    if (record["start"], record["end"]) != (DOWNLOAD_START, DOWNLOAD_END):
        return None
    return record["scenes"].get(site_id)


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
    """Return the days of one year that lie in the download period."""
    start = max(DOWNLOAD_START, date(year, 1, 1))
    end = min(DOWNLOAD_END, date(year, 12, 31))
    if start > end:
        return []
    return [
        start + timedelta(days=offset)
        for offset in range((end - start).days + 1)
    ]


def download_years() -> list[int]:
    """Return the calendar years of the download period."""
    return list(range(DOWNLOAD_START.year, DOWNLOAD_END.year + 1))


def requested_period(
    year: int | None = None,
    start: date | None = None,
    end: date | None = None,
) -> tuple[date, date]:
    """Resolve the dates of a step: one year, given dates, or the whole download period."""
    if year is not None:
        if start is not None or end is not None:
            raise ValueError("--year cannot be combined with --start-date or --end-date.")
        days = dates_for_year(year)
        if not days:
            raise ValueError(
                f"The year {year} lies outside the download period, "
                f"{DOWNLOAD_START} to {DOWNLOAD_END}."
            )
        return days[0], days[-1]
    start = start or DOWNLOAD_START
    end = end or DOWNLOAD_END
    if start > end:
        raise ValueError("--start-date must not follow --end-date.")
    return start, end


def requested_blocks(
    year: int | None = None,
    start: date | None = None,
    end: date | None = None,
) -> list[tuple[date, date]]:
    """Split the dates of a download into calendar years, unless they are given by hand."""
    if year is None and start is None and end is None:
        return [requested_period(year=item) for item in download_years()]
    return [requested_period(year, start, end)]


def block_label(start: date, end: date) -> str:
    """Name a block of days in file names: its year when it is complete, or both dates."""
    days = dates_for_year(start.year)
    if days and (start, end) == (days[0], days[-1]):
        return f"{start:%Y}"
    return f"{start:%Y%m%d}_{end:%Y%m%d}"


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
    """Validate a GeoTIFF against the expected grid, bands, version, and value range."""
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
