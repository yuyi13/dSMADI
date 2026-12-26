# Analysis scripts

**Status: Reference-only.** These scripts record the analyses behind the dSMADI paper. They read tower, satellite and reanalysis inputs and intermediate files that are not public, so they cannot run elsewhere as written. Read them as the method; run the [figure scripts](../figures/) to redraw the figures and the supplementary tables from the released source data. The scripts that produce the indices themselves are in [`pipeline/`](../../pipeline/).

The scripts keep the original paths of the project's storage. In their headers, `<store>` stands for the project data folder, and the header of each script names its inputs and outputs. Step numbers group the scripts by stage, and the suffix gives the order within a stage. The folder `functions/` holds shared functions and `tests/` holds the checks of stage 6.

The last column names the figures and tables of the paper and its supplement (S) that rest on a step, directly or through a later step.

| Step | Script | What it does | Figures and tables |
|---|---|---|---|
| | **1. Tower data** | | |
| 1.1 | `step1.1_look_up_emissivity.R` | Adds the monthly broadband emissivity of each tower to the site table | Figs. 12, 16, S5 |
| 1.2 | `step1.2_extract_tower_series.R` | Extracts in-situ LST and soil moisture and the satellite inputs and indices at each tower, at the Himawari overpass times | Figs. 12, 13, 16, S5, S6 |
| 1.3 | `step1.3_extract_multi_scale_series.R` | Extracts the condition indices and the index at each tower pixel at 10 km, 5 km and 100 m | – (check) |
| 1.4 | `step1.4_normalise_tower_series.R` | Calculates the condition indices of the tower reference | Figs. 12, 16 |
| 1.5 | `step1.5_extract_tower_pixel_series.R` | Extracts daily components and inputs at each tower pixel for several spatial supports and input sources | Input of stages 5 to 7 |
| 1.6 | `step1.6_build_tower_daily_table.R` | Builds the daily tower table of ESI, evapotranspiration, soil moisture, precipitation and tower condition indices | Input of stages 5 to 7 |
| 1.7 | `step1.7_download_point_series.py` | Downloads Earth Engine point series at the towers for the sensitivity tests | Table S4 |
| | **2. ECOSTRESS evaporative stress index (ESI)** | | |
| 2.1 | `step2.1_process_ecostress_esi.R` | Mosaics the clear ECOSTRESS scenes of each day on the 100 m grid of each tile | Figs. 8–11, S9 |
| 2.2 | `step2.2_composite_ecostress_esi.R` | Composites daily ESI into weekly and monthly medians | Figs. 8–11, S9 |
| 2.3 | `step2.3_calculate_spatial_variability.R` | Calculates the median climatologies of dSMADI and ESI and their spatial standard deviation in a moving window | Figs. 8, 9 |
| 2.4 | `step2.4_correlate_components_esi_signed.R` | Calculates signed rank correlations of ESI with dSMADI and its components at Yanco, by week and cropland class | Figs. 11, S9 |
| | **3. Standardised Precipitation Evapotranspiration Index (SPEI)** | | |
| 3.1 | `step3.1_correlate_smadi_spei.R` | Calculates the absolute correlation of monthly SMADI and rSMCI with CHIRPS-GLEAM SPEI at five timescales | Figs. 5, S4 |
| 3.2 | `step3.2_correlate_smadi_spei_signed.R` | Calculates the same correlations with their sign and p values | – (check) |
| | **4. Landsat reference at Yanco and the Coleambally Irrigation Area (CIA)** | | |
| 4.1 | `step4.1_calculate_yanco_landsat_indices.R` | Calculates clear-day condition indices from Landsat and upscaled soil moisture | Fig. 7 |
| 4.2 | `step4.2_derive_cia_ndvi_vwi.py` | Derives monthly Landsat NDVI, vegetation water index and true-colour images over the CIA | Fig. C1 |
| | **5. Relative importance of the components** | | |
| 5.1 | `step5.1_decompose_smadi_australia.R` | Decomposes the variance of weekly 5 km SMADI over Australia | Figs. 14, S14; Table S6 |
| 5.2 | `step5.2_decompose_dsmadi_tiles.R` | Decomposes the variance of weekly 100 m dSMADI in the 12 tower tiles | Fig. 15; Table S7 |
| 5.3 | `step5.3_decompose_with_common_soil_moisture.R` | Repeats the decomposition with common soil moisture and supports, and stratifies the maps by land cover | Fig. S16; Tables S6, S7 |
| 5.4 | `step5.4_relate_decomposition_to_aridity.R` | Relates the importance of the vegetation term to site water availability | – (check) |
| | **6. Input products** | | |
| 6.1 | `step6.1_download_viirs_ndvi.py` | Downloads VIIRS NDVI and resamples it onto the MODIS grid of each tile | Figs. S7, S8 |
| 6.2 | `step6.2_compare_modis_viirs_ndvi.R` | Compares MODIS and VIIRS NDVI at the towers | Figs. S7, S8 |
| 6.3 | `step6.3_compare_input_stacks.R` | Compares the Australian input stack with that of the northern-hemisphere sites | Table S4 |
| | **7. Site-level tests** | | |
| 7.1 | `step7.1_build_configurations.R` | Builds controlled input and spatial support configurations of the index at each tower, including a Landsat-only one | Input of steps 5.3, 6.3 and 7.2 to 7.5 |
| 7.2 | `step7.2_run_site_level_tests.R` | Tests configurations, components, moisture regimes and lead-lag behaviour against tower references | Figs. S10–S13; Tables S1–S3 |
| 7.3 | `step7.3_test_bounds_sensitivity.R` | Tests the sensitivity to the period of the normalisation bounds | Fig. S1 |
| 7.4 | `step7.4_propagate_uncertainty.R` | Propagates input and normalisation uncertainty by Monte Carlo simulation | Fig. S15 |
| 7.5 | `step7.5_bootstrap_moisture_regimes.R` | Stores the bootstrap replicates of the moisture-regime correlations | Fig. S12 |
| | **8. Northern-hemisphere sites** | | |
| 8.1 | `step8.1_download_site_worldcover.py` | Downloads ESA WorldCover rasters for the three site regions | Figs. 1, 18, A1 |
| 8.1 | `step8.1_download_true_colour_chips.py` | Downloads Landsat true-colour composites of the display windows | Fig. A1 |
| 8.1 | `step8.1_download_true_colour_regions.py` | Downloads Landsat true-colour composites of the full site regions | Fig. A1 |
| 8.2 | `step8.2_select_drought_event_windows.R` | Selects the 5 km display windows of the drought periods | Figs. 18, A1 |
| 8.3 | `step8.3_compare_northern_components.R` | Compares the index components with tower counterparts and summarises land cover within 5 km cells | Table S5 |
| 8.4 | `step8.4_build_study_site_table.R` | Joins the 15 study sites in one table and adds their climate classes | Tables 3, A2 |
| | **9. Inputs of the public parts of this repository** | | |
| 9.1 | `step9.1_extract_figure_source_data.R` | Extracts the source data of the figures and of the supplementary tables | All scripted figures; Tables S1–S7 |
| 9.2 | `step9.2_extract_demo_inputs.R` | Extracts the daily inputs of step 1 of the demo and the released week that checks it | The [demo](../../demo/) |

The other figures rest on the [pipeline](../../pipeline/): Figs. 4, 6, 7, 10, S2 and S3 show its composites, Figs. B1 and D1 its intermediate images, Fig. 13 the evaporative stress of [`pipeline/fluxnet/`](../../pipeline/fluxnet/), and Fig. 18 the evaluation of [`pipeline/global/`](../../pipeline/global/).

## Notes on the scripts

These points matter for anyone who reads the code next to the paper.

- `step2.3` was run with windows of 101, 51 and 11 pixels. The paper uses the window of 101 × 101 pixels, about 10 km (Eq. 8), and the script is set to this value.
- Steps marked *check* tested an assumption, and the paper does not show their result.
- `step3.1` returns absolute correlations, as in Fig. 5 of the paper. The maps of Fig. S4 come from a run of the same analysis on SMADI before the logarithm, limited to 5. `step3.2` keeps the sign and adds the p values.
- `step4.1` provides the Landsat rows of Fig. 7. The Landsat-only comparison of the paper is built in `step7.1`.
- `step5.1` and `step5.2` also calculate Sobol and Shapley attributions. The paper reports the Taylor series decomposition.
- `step5.1` writes to `relative_imp_aus_fast/`, and `step5.3` and the figures read `relative_imp_aus/` from an earlier run. The Taylor maps in the two folders are identical.
- `step5.1` writes empty rasters into its input folders for weeks without data.
- `step6.2` flags outliers and calculates the metrics. The figure scripts draw Figs. S7 and S8.
- `step8.2` searches for windows close to each tower. The windows of US-Mo3 and CH-Oe2 in Figs. 18 and A1 were placed by hand afterwards; the centres that the figures use are in [`figA1_sites.csv`](../figures/source_data/figA1_sites.csv).
- `step8.4` reads the climate class at each tower from the map of [Beck et al. (2023)](https://doi.org/10.6084/m9.figshare.21789074). At US-Mo3 the map gives Dfa. The site table and Table A2 of the paper keep Cfa.

## Tests

Two tests check step 6 with small synthetic values. They need no project data:

```bash
python -m pytest scripts/analysis/tests/test_download_viirs_ndvi.py
Rscript scripts/analysis/tests/test_compare_modis_viirs_ndvi.R
```

## Step 9.1 and the figure source data

`step9.1_extract_figure_source_data.R` reads the processing store and writes the compact files that the figure scripts plot. Each figure has one function `extract_fig<number>()` and each supplementary table one function `extract_tabS<number>()`; the files `functions/extract_*.R` group them by the kind of data. The step runs all of them or those named as arguments:

```bash
DSMADI_DATA_ROOT=<store> DSMADI_LAYERS_ROOT=<layers> \
  Rscript scripts/analysis/step9.1_extract_figure_source_data.R fig05 figS04 tabS01
```

| Variable | Meaning |
|---|---|
| `DSMADI_DATA_ROOT` | Processing store of the project |
| `DSMADI_LAYERS_ROOT` | Public layers: WorldCover, SPEI and outlines |
| `DSMADI_SOURCE_DATA_DIR` | Output folder; `scripts/figures/source_data/` when it is not set |
| `DSMADI_LANDSAT_SCENE_DIR`, `DSMADI_SENTINEL2_FILE`, `DSMADI_HIMAWARI_ROOT` | Single inputs outside the store for Figs. 7, 17 and B1 |

The step ran in December 2026. It serves as a record, because the processing store is not public.
