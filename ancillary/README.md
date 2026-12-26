# Ancillary data

Small files that several scripts share. The site table of the global pipeline is in [`pipeline/global/config/`](../pipeline/global/config/).

| File | Content | Source |
|---|---|---|
| `study_sites.csv` | The 12 OzFlux sites of the paper, one row per site | Compiled for the paper; emissivity from step 1.1 of the [analysis](../scripts/analysis/) |
| `all_study_sites.csv` | The 15 sites of the paper, 12 of OzFlux and three of FLUXNET, with their climate classes | Joined by step 8.4 of the [analysis](../scripts/analysis/) |
| `northern_site_metadata.csv` | Extent of the 1° × 1° region and a clear Landsat 9 image for each of the three FLUXNET sites | Compiled for the paper |
| `australia_coastline.geojson` | Coastline of Australia and its neighbours for the maps | World map of the R package [maps](https://cran.r-project.org/package=maps) 3.4.3, which is based on Natural Earth |
| `wheat_sheep_zone.geojson` | Outline of the wheat–sheep zone (WSZ) of the paper, the union of 14 grain-growing subregions of Australia | Simplified from the polygon of the analysis, with a tolerance of 0.002° |
| `demo_coleambally/` | Inputs of step 1 of the [demo](../demo/), which calculates one week: daily values and the monthly bounds, see below | Cut from the data of the [Australian pipeline](../pipeline/australia/) by step 9.2 of the [analysis](../scripts/analysis/) |

The analysis used the original polygon. On the 5 km grid, the original and the simplified zone cover 45,875 and 45,867 grid points, and they differ in 36 points on the edge.

## Columns of the site tables

`study_sites.csv` has all columns below. `all_study_sites.csv` has all but the emissivity; its site codes start with the country (`AU-YNC`), and its column `climate` holds the Köppen–Geiger class.

| Column | Content |
|---|---|
| `sitename`, `siteid` | Name and three-letter code of the site |
| `lat`, `lon` | Position of the flux tower in degrees (WGS 84) |
| `timezone`, `standard_timezone` | Time zone of the site, and a zone with the same standard time without daylight saving |
| `climate`, `landcover` | Broad climate class, and land cover class at the tower (`vege` or `bare`) |
| `landsat_tile.s.` | Landsat path and row (WRS-2) of the scenes used |
| `xmn`, `xmx`, `ymn`, `ymx` | Extent of the 1° × 1° tile in degrees |
| `emis_01` to `emis_12` | Broadband emissivity in each calendar month, for the LST of the tower |

## Inputs of the demo

The rasters in `demo_coleambally/` cover 146.05–146.15° E and 34.65–34.75° S, and hold unrounded 32-bit values. The names of the layers are the days, or the calendar month and the bound (`lower` for the 2.5th and `upper` for the 97.5th percentile of 2016–2023). The monthly maps that step 2 of the demo plots are in [`scripts/figures/source_data/`](../scripts/figures/source_data/).

| File | Content | Unit | Source |
|---|---|---|---|
| `sm_sgrafs_1km_daily.tif` | Near-surface soil moisture, 27 September to 3 October 2019, 0.01°, with a margin of 0.03° | m³ m⁻³ | S-GRAFS, Australian National University |
| `sm_sgrafs_1km_bounds.tif` | Bounds of the soil moisture in September and October | m³ m⁻³ | Step 4.1 of the Australian pipeline |
| `lst_fused_100m_daily.tif` | Land surface temperature at 10:00 local solar time, 27 September to 3 October 2019, 0.001° | K | Himawari-8 and Landsat 8, fused with ubESTARFM |
| `lst_fused_100m_bounds.tif` | Bounds of the land surface temperature in September and October | K | Step 4.1 |
| `ndvi_fused_100m_daily.tif` | NDVI, 11 to 17 October 2019, which is 14 days later, 0.001° | – | MODIS MCD43A4 and Landsat 8, fused with ubESTARFM |
| `ndvi_fused_100m_bounds.tif` | Bounds of the NDVI in October | – | Step 4.1 |

## Licences

Each source keeps its own terms; please follow them when you reuse these files.

| File | Terms |
|---|---|
| `study_sites.csv`, `all_study_sites.csv`, `northern_site_metadata.csv` | Compiled by the authors, [MIT](../LICENSE) with the code. The climate classes come from the maps of [Beck et al. (2023)](https://doi.org/10.6084/m9.figshare.21789074), CC BY 4.0. The emissivity values come from the Baseline Fit Emissivity Database of the University of Wisconsin (Seemann et al., 2008) |
| `australia_coastline.geojson` | Natural Earth, public domain |
| `wheat_sheep_zone.geojson` | Dissolved and simplified by the authors from a polygon layer of 14 grain-growing subregions; the terms of that layer apply |
| `demo_coleambally/sm_*` | S-GRAFS version 2 at 1 km (Tian et al., 2023), Australian National University, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) as stated in the source files. The global product at 10 km is at [doi:10.5281/zenodo.7553987](https://doi.org/10.5281/zenodo.7553987) |
| `demo_coleambally/lst_*`, `ndvi_*` | Calculated by the authors from the [Himawari LST](https://doi.org/10.25901/1hww-x877) of the Australian National University, MODIS MCD43A4 (NASA) and [Landsat 8](https://doi.org/10.26186/148693) (Geoscience Australia), [MIT](../LICENSE) with the code |
