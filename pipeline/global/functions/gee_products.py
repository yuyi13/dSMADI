#!/usr/bin/env python3
"""
Script: gee_products.py
Objective: Define Earth Engine product expressions, QA masks, timing selection, and reprojection specifications.
Author: Yi Yu (with assistance from Codex and Claude)
Created: 2026-06-20
Last updated: 2026-08-25
Inputs: Product key, date, site definition, and Earth Engine collections.
Outputs: Product specifications, Earth Engine images, and download parameters.
Usage: Imported by step1.2_download_satellite_inputs.py and step2.4_prepare_landsat.py.
Dependencies: earthengine-api, global_common
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import date, datetime, timedelta, timezone
from typing import Mapping, Sequence

from global_common import GridSpec, Site, local_solar_target_utc


LANDSAT_SR_SCALE = 0.0000275
LANDSAT_SR_OFFSET = -0.2
LANDSAT_LST_SCALE = 0.00341802
LANDSAT_LST_OFFSET = 149.0
MCD43A4_MAX_PROCESSED_MANDATORY_QUALITY = 1
MCD43A4_QUALITY_POLICY = "full_and_magnitude_inversions"
VNP43IA4_MAX_PROCESSED_MANDATORY_QUALITY = 1
VNP43IA4_QUALITY_POLICY = "full_and_magnitude_inversions"


def mcd43a4_mandatory_quality_is_processed(value: int) -> bool:
    """Return whether an MCD43A4 mandatory QA code is a processed value."""
    return 0 <= int(value) <= MCD43A4_MAX_PROCESSED_MANDATORY_QUALITY


def vnp43ia4_mandatory_quality_is_processed(value: int) -> bool:
    """Return whether a VNP43IA4 mandatory QA code is processed."""
    return 0 <= int(value) <= VNP43IA4_MAX_PROCESSED_MANDATORY_QUALITY


class _LazyEarthEngine:
    """Import the Earth Engine client only when an EE operation is requested."""

    _module = None

    def __getattr__(self, name):
        if self._module is None:
            import ee as earth_engine

            self._module = earth_engine
        return getattr(self._module, name)


ee = _LazyEarthEngine()


@dataclass(frozen=True)
class ProductSpec:
    """Product output, grid, range, and resampling contract."""

    key: str
    collection: str
    output_bands: tuple[str, ...]
    intermediate_resolution: float | None
    moderate_resampling: Mapping[str, str]
    fusion_resampling: Mapping[str, str]
    value_range: tuple[float, float] | None
    processing_version: str

    def resampling_for(self, target: str, band: str) -> str:
        """Return the required resampling method for one target and band."""
        if target == "moderate":
            mapping = self.moderate_resampling
        elif target == "fusion":
            mapping = self.fusion_resampling
        else:
            raise ValueError(f"Unknown resampling target: {target}")
        if band not in mapping:
            raise KeyError(
                f"No {target} resampling rule for {self.key}:{band}"
            )
        return mapping[band]


PRODUCT_SPECS = {
    "modis_ndvi": ProductSpec(
        key="modis_ndvi",
        collection="MODIS/061/MCD43A4",
        output_bands=("MODIS_NDVI_NBAR",),
        intermediate_resolution=0.005,
        moderate_resampling={"MODIS_NDVI_NBAR": "bilinear"},
        fusion_resampling={"MODIS_NDVI_NBAR": "nearest"},
        value_range=(-1.0, 1.0),
        processing_version="native_to_wgs84_0p005_all_processed_v2",
    ),
    "viirs_ndvi": ProductSpec(
        key="viirs_ndvi",
        collection="NASA/VIIRS/002/VNP43IA4",
        output_bands=("VIIRS_NDVI_NBAR",),
        intermediate_resolution=0.005,
        moderate_resampling={"VIIRS_NDVI_NBAR": "bilinear"},
        fusion_resampling={"VIIRS_NDVI_NBAR": "nearest"},
        value_range=(-1.0, 1.0),
        processing_version="native_to_wgs84_0p005_all_processed_v2",
    ),
    "modis_lst": ProductSpec(
        key="modis_lst",
        collection="MODIS/061/MOD21A1D",
        output_bands=("LST_1KM", "QC", "View_Time"),
        intermediate_resolution=0.01,
        moderate_resampling={
            "LST_1KM": "bilinear",
            "QC": "nearest",
            "View_Time": "nearest",
        },
        fusion_resampling={
            "LST_1KM": "nearest",
            "QC": "nearest",
            "View_Time": "nearest",
        },
        value_range=None,
        processing_version="native_to_wgs84_0p01_v1",
    ),
    "smap": ProductSpec(
        key="smap",
        collection="NASA/SMAP/SPL4SMGP/008",
        output_bands=("sm_surface", "sm_rootzone"),
        intermediate_resolution=0.1,
        moderate_resampling={
            "sm_surface": "bilinear",
            "sm_rootzone": "bilinear",
        },
        fusion_resampling={
            "sm_surface": "bilinear",
            "sm_rootzone": "bilinear",
        },
        value_range=(0.0, 0.9),
        processing_version="native_to_wgs84_0p1_local10_v1",
    ),
    "landsat": ProductSpec(
        key="landsat",
        collection="LANDSAT/LC08_C02_T1_L2+LC09",
        output_bands=("SR_B4", "SR_B5", "ST_B10", "QA_PIXEL"),
        intermediate_resolution=None,
        moderate_resampling={},
        fusion_resampling={},
        value_range=None,
        processing_version="landsat_c2_l2_native30m_tiled_v1",
    ),
}


def product_spec(product: str) -> ProductSpec:
    """Return a product specification or reject an unknown key."""
    try:
        return PRODUCT_SPECS[product]
    except KeyError as error:
        raise ValueError(f"Unknown product: {product}") from error


def landsat_reflectance_from_dn(dn: float) -> float:
    """Apply Landsat Collection 2 Level 2 surface-reflectance scaling."""
    return dn * LANDSAT_SR_SCALE + LANDSAT_SR_OFFSET


def landsat_lst_from_dn(dn: float) -> float:
    """Apply Landsat Collection 2 Level 2 surface-temperature scaling."""
    return dn * LANDSAT_LST_SCALE + LANDSAT_LST_OFFSET


def nearest_smap_timestamp(
    day: date,
    longitude: float,
    candidates: Sequence[datetime],
) -> tuple[datetime, float]:
    """Select the timestamp nearest 10:00 local solar time."""
    if not candidates:
        raise ValueError("No SMAP timestamps were supplied.")
    target = local_solar_target_utc(day, longitude)
    normalized = [
        item if item.tzinfo is not None else item.replace(tzinfo=timezone.utc)
        for item in candidates
    ]
    selected = min(
        normalized,
        key=lambda item: abs((item - target).total_seconds()),
    )
    difference_hours = abs((selected - target).total_seconds()) / 3600.0
    return selected, difference_hours


def _region(site: Site) -> ee.Geometry:
    return ee.Geometry.Rectangle(
        list(site.bounds),
        proj="EPSG:4326",
        geodesic=False,
    )


def _first_daily_image(
    collection: str,
    day: date,
    site: Site,
) -> ee.Image:
    end = day + timedelta(days=1)
    return ee.Image(
        ee.ImageCollection(collection)
        .filterDate(day.isoformat(), end.isoformat())
        .filterBounds(_region(site))
        .sort("system:time_start")
        .first()
    )


def _build_modis_ndvi(day: date, site: Site) -> ee.Image:
    image = _first_daily_image(PRODUCT_SPECS["modis_ndvi"].collection, day, site)
    red = image.select("Nadir_Reflectance_Band1")
    nir = image.select("Nadir_Reflectance_Band2")
    red_quality = image.select(
        "BRDF_Albedo_Band_Mandatory_Quality_Band1"
    )
    nir_quality = image.select(
        "BRDF_Albedo_Band_Mandatory_Quality_Band2"
    )
    denominator = nir.add(red)
    quality_mask = red_quality.lte(
        MCD43A4_MAX_PROCESSED_MANDATORY_QUALITY
    ).And(
        nir_quality.lte(MCD43A4_MAX_PROCESSED_MANDATORY_QUALITY)
    )
    return (
        nir.subtract(red)
        .divide(denominator)
        .updateMask(quality_mask)
        .updateMask(denominator.gt(0))
        .rename("MODIS_NDVI_NBAR")
        .toFloat()
    )


def _build_viirs_ndvi(day: date, site: Site) -> ee.Image:
    image = _first_daily_image(PRODUCT_SPECS["viirs_ndvi"].collection, day, site)
    red = image.select("Nadir_Reflectance_I1")
    nir = image.select("Nadir_Reflectance_I2")
    red_quality = image.select("BRDF_Albedo_Band_Mandatory_Quality_I1")
    nir_quality = image.select("BRDF_Albedo_Band_Mandatory_Quality_I2")
    denominator = nir.add(red)
    quality_mask = red_quality.lte(
        VNP43IA4_MAX_PROCESSED_MANDATORY_QUALITY
    ).And(
        nir_quality.lte(VNP43IA4_MAX_PROCESSED_MANDATORY_QUALITY)
    )
    return (
        nir.subtract(red)
        .divide(denominator)
        .updateMask(quality_mask)
        .updateMask(denominator.gt(0))
        .rename("VIIRS_NDVI_NBAR")
        .toFloat()
    )


def _build_modis_lst(day: date, site: Site) -> ee.Image:
    image = _first_daily_image(PRODUCT_SPECS["modis_lst"].collection, day, site)
    quality = image.select("QC")
    valid = quality.bitwiseAnd(3).lte(1)
    lst = image.select("LST_1KM").updateMask(valid).toFloat()
    return lst.addBands(
        [
            quality.updateMask(valid).toFloat(),
            image.select("View_Time").updateMask(valid).toFloat(),
        ]
    ).rename(["LST_1KM", "QC", "View_Time"])


def select_smap_image(
    day: date,
    site: Site,
) -> tuple[ee.Image, datetime, float]:
    """Select the SMAP image nearest 10:00 local solar time."""
    target = local_solar_target_utc(day, site.lon)
    start = target - timedelta(hours=4)
    end = target + timedelta(hours=4)
    collection = (
        ee.ImageCollection(PRODUCT_SPECS["smap"].collection)
        .filterDate(start.isoformat(), end.isoformat())
        .filterBounds(_region(site))
    )
    timestamps_ms = collection.aggregate_array("system:time_start").getInfo()
    candidates = [
        datetime.fromtimestamp(item / 1000.0, tz=timezone.utc)
        for item in timestamps_ms
    ]
    selected_time, difference_hours = nearest_smap_timestamp(
        day,
        site.lon,
        candidates,
    )
    selected_ms = round(selected_time.timestamp() * 1000)
    image = ee.Image(
        collection.filter(
            ee.Filter.eq("system:time_start", selected_ms)
        ).first()
    )
    return (
        image.select(["sm_surface", "sm_rootzone"]).toFloat(),
        selected_time,
        difference_hours,
    )


def build_daily_image(product: str, day: date, site: Site) -> ee.Image:
    """Build one quality-masked daily moderate-resolution product."""
    if product == "modis_ndvi":
        return _build_modis_ndvi(day, site)
    if product == "viirs_ndvi":
        return _build_viirs_ndvi(day, site)
    if product == "modis_lst":
        return _build_modis_lst(day, site)
    if product == "smap":
        return select_smap_image(day, site)[0]
    raise ValueError(f"Daily image is not defined for product: {product}")


def _mask_landsat(image: ee.Image) -> ee.Image:
    qa = image.select("QA_PIXEL")
    clear = qa.bitwiseAnd(0b111111).eq(0)
    return image.select(
        ["SR_B4", "SR_B5", "ST_B10", "QA_PIXEL"]
    ).updateMask(clear).toFloat()


def build_landsat_collection(
    start: date,
    end: date,
    site: Site,
    wrs_path: int,
    wrs_row: int,
) -> ee.ImageCollection:
    """Build the merged L2SP Landsat 8/9 collection for one exact WRS scene."""
    region = _region(site)
    common_filter = (
        ee.Filter.date(start.isoformat(), end.isoformat()),
        ee.Filter.bounds(region),
        ee.Filter.eq("PROCESSING_LEVEL", "L2SP"),
        ee.Filter.eq("WRS_PATH", int(wrs_path)),
        ee.Filter.eq("WRS_ROW", int(wrs_row)),
    )
    landsat8 = ee.ImageCollection("LANDSAT/LC08/C02/T1_L2").filter(
        ee.Filter.And(*common_filter)
    )
    landsat9 = ee.ImageCollection("LANDSAT/LC09/C02/T1_L2").filter(
        ee.Filter.And(*common_filter)
    )
    return landsat8.merge(landsat9).map(_mask_landsat).sort(
        "system:time_start"
    )


def intermediate_parameters(
    product: str,
    site: Site,
    day: date,
) -> dict[str, object]:
    """Create exact Earth Engine parameters for an intermediate grid."""
    spec = product_spec(product)
    if spec.intermediate_resolution is None:
        raise ValueError(f"{product} has no intermediate geographic grid.")
    grid = GridSpec.for_site(site, spec.intermediate_resolution)
    return {
        "name": f"{product}_{site.site_id}_{day:%Y%m%d}",
        "crs": grid.crs,
        "crs_transform": list(grid.transform)[:6],
        "dimensions": [grid.width, grid.height],
        "format": "GEO_TIFF",
        "filePerBand": False,
    }
