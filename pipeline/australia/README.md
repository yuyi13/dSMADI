# Australian pipeline

**Status: Reference-only.** These scripts produced the Australian indices of the paper and of the [dSMADI dataset](https://doi.org/10.5281/zenodo.22622492): SMADI at 5 km for the whole continent, and dSMADI at 100 m for 12 tiles of 1° × 1° around OzFlux towers. They need the high-performance computing (HPC) environment of the National Computational Infrastructure (NCI), and inputs that are not public. To calculate the index yourself, use the [global pipeline](../global/), which reads public archives and covers Australia as well.

## Where it runs

- **System.** The Landsat stage (steps 1.1–1.5) and step 2.3 ran on Gadi, the supercomputer of the [NCI](https://nci.org.au) in Canberra. The other steps ran on a second HPC system, so their paths have to be changed for a run on Gadi. The parallel steps start 3 to 25 processes on one node.
- **Access.** An account on Gadi needs an NCI project with computing time. The Landsat scenes are read in place from two data collections, whose NCI projects you join: `da82` (USGS Landsat Level 1, step 1.1) and `xu18` ([Geoscience Australia Landsat Analysis Ready Data Collection 3](https://doi.org/10.25914/6099413995ed0), steps 1.2–1.4).
- **Other inputs.** Himawari LST of the Australian National University (version 1.4.1), MODIS MCD43A4 NDVI, SMAP Level 2 soil moisture and S-GRAFS soil moisture at 1 km were read from project storage. Public copies exist of the [Himawari LST](https://doi.org/10.25901/1hww-x877), the [MODIS reflectance](https://doi.org/10.5067/MODIS/MCD43A4.061) and the [SMAP soil moisture](https://doi.org/10.5067/BN36FXOMMC4C). The SMAP link leads to version 6; the scripts do not record the version that they read. S-GRAFS is public [at 10 km](https://doi.org/10.5281/zenodo.7553987) only.

## Steps

The scripts keep the original paths of the project storage, written below as `<store>`. Scripts that share a step number are parallel variants of one step: names with `_australia` belong to the 5 km index, and names with `_tiles` to the 100 m index.

| Step | Script | What it does | Writes to |
|---|---|---|---|
| | **1. Landsat LST and NDVI** | | |
| 1.1 | `step1.1_calculate_landsat_lst_collection1.py` | Calculates Landsat 8 LST with a split-window algorithm from Collection 1 scenes | `<store>/0_landsat_lst/` |
| 1.1 | `step1.1_calculate_landsat_lst_collection2.py` | Does the same for Landsat 8 and 9 scenes of Collection 2 | `<store>/0_landsat_lst/` |
| 1.2 | `step1.2_mask_landsat_lst.R` | Masks cloud and cloud shadow and resamples the scenes to the tiles | `<store>/1_landsat_lst_masked/` |
| 1.3 | `step1.3_add_landsat_acquisition_time.R` | Adds the acquisition time (UTC) to the file names | `<store>/1_landsat_lst_masked_UTCtime/` |
| 1.4 | `step1.4_calculate_landsat_ndvi.R` | Calculates NDVI from NBAR reflectance and masks cloud and cloud shadow | `<store>/0_landsat_ndvi/`, `<store>/0_ndvi_masked/` |
| 1.5 | `step1.5_fill_landsat_gaps.R` | Fills cloud gaps by linear interpolation over at most three scenes | `<store>/1_landsat_lst_interp/`, `<store>/1_landsat_ndvi_interp/` |
| | **2. Himawari LST and MODIS NDVI** | | |
| 2.1 | `step2.1_compose_himawari_lst_10am.R` | Composes daily LST of Australia at 10:00 local solar time | `<store>/1_himawari_lst_10am_local/` |
| 2.2 | `step2.2_crop_himawari_lst.R` | Crops the LST at the Landsat overpass time to the tiles | `<store>/2_himawari_lst_masked/` |
| 2.2 | `step2.2_crop_modis_ndvi.R` | Crops the daily MODIS NDVI to the tiles | `<store>/2_modis_ndvi_nbar/` |
| 2.3 | `step2.3_fill_himawari_gaps.R` | Fills cloud gaps of the cropped LST by linear interpolation over at most eight days | `<store>/2_himawari_lst_interp/` |
| | **3. Spatiotemporal fusion** | | |
| 3.1 | `step3.1_fuse_lst_ubestarfm.R` | Fuses Himawari and Landsat LST to daily 100 m with ubESTARFM | `<store>/3_downscaled_lst/` |
| 3.2 | `step3.2_fuse_ndvi_ubestarfm.R` | Fuses MODIS and Landsat NDVI to daily 100 m with ubESTARFM | `<store>/3_downscaled_ndvi_ubestarfm/` |
| 3.3 | `step3.3_fuse_ndvi_estarfm.R` | Repeats the NDVI fusion with ESTARFM, for the comparison of the two methods | `<store>/3_downscaled_ndvi/` |
| | **4. Condition indices** | | |
| 4.1 | `step4.1_calculate_bounds_australia.R` | Calculates the 2.5th and 97.5th percentiles of each input per location and calendar month | `<store>/1_cond_index_cap/ci/aus/` |
| 4.1 | `step4.1_calculate_bounds_tiles.R` | Does the same for the fused inputs of the tiles | `<store>/1_cond_index_cap/ci/local/` |
| 4.2 | `step4.2_calculate_condition_indices_australia.R` | Calculates daily rSMCI, rTCI and VCI on the grid of each input | `<store>/1_multi_ci_aus/<index>/daily/` |
| 4.2 | `step4.2_calculate_condition_indices_tiles.R` | Calculates daily rSMCI, rTCI and VCI at 100 m | `<store>/4_multi_ci_local/<site>/<index>/daily/` |
| 4.3 | `step4.3_regrid_condition_indices_5km.R` | Resamples the continental indices to the common 0.05° grid | `<store>/1_multi_ci_aus/<index>/daily_5km/` |
| | **5. Index** | | |
| 5.1 | `step5.1_calculate_smadi_5km.R` | Calculates daily SMADI at 5 km, raw and on the logarithmic scale | `<store>/1_smadi_aus_10amlocal_5km/` |
| 5.2 | `step5.2_calculate_raw_dsmadi_100m.R` | Calculates daily raw dSMADI at 100 m | `<store>/4_smadi_local_100m/` |
| 5.3 | `step5.3_scale_dsmadi_100m.R` | Puts dSMADI on the logarithmic scale | `<store>/4_smadi_local_logScaling/` |
| | **6. Composites** | | |
| 6.1 | `step6.1_composite_australia_weekly.R` | Calculates weekly medians of the 5 km index and its components | `<store>/1_smadi_aus_10amlocal_5km/`, `<store>/1_multi_ci_aus/` |
| 6.1 | `step6.1_composite_australia_monthly.R` | Calculates monthly medians of the 5 km index and its components | `<store>/1_smadi_aus_10amlocal_5km/`, `<store>/1_multi_ci_aus/` |
| 6.1 | `step6.1_composite_tiles_weekly.R` | Calculates weekly medians of the 100 m index and its components | `<store>/4_smadi_local_logScaling/`, `<store>/4_multi_ci_local/` |
| 6.2 | `step6.2_composite_dsmadi_monthly.R` | Calculates monthly medians of the 100 m index | `<store>/4_smadi_local_logScaling/` |

## Choices in the processing

- **LST time.** The 5 km index uses Himawari LST at 10:00 local solar time across the continent. The tiles use the 10-minute observation closest to the first Landsat overpass.
- **Image pairs.** A Landsat scene serves as an image pair when its file is larger than 2.5 MB, which leaves out mostly cloudy scenes, and when the coarse image of the same day has valid values in more than 66% of the tile.
- **Lag.** The index of a day uses the VCI of 14 days later. The weekly VCI composites carry no lag, and the monthly VCI composites of the 5 km index include it.
- **Composites.** All composites are medians of the valid days. The weekly rTCI of the tiles counts only days with valid values in more than 66% of the tile and needs at least two of them.

## External code

| Code | Used in | Purpose |
|---|---|---|
| [ubESTARFM](https://github.com/yuyi13/ubESTARFM), tag [`v2.0.0`](https://github.com/yuyi13/ubESTARFM/tree/v2.0.0/0_algorithm) | Stage 3 | Fusion; `method = "zero bias"` is ubESTARFM and `method = "baseline"` is ESTARFM |
| [pylandtemp](https://github.com/pylandtemp/pylandtemp) | Step 1.1 | Split-window LST, with emissivity from NDVI |
| [ImageFusion](https://github.com/JohMast/ImageFusion) | Steps 1.5 and 2.3 | Linear interpolation through time |
| [streamMetabolizer](https://github.com/DOI-USGS/streamMetabolizer) | Step 2.1 | Conversion between UTC and solar time |

## Notes on the scripts

The scripts were tidied from the code that made the published data. Headers, comments and layout changed. A comparison of the parsed code with the originals found the calculations unchanged, apart from the changes listed here:

- Four scripts had last been run for a part of the data and are restored to the complete run. `step4.1_calculate_bounds_australia.R` calculates the bounds of all four inputs, `step4.3` and `step5.1` start on 1 January 2016, and `step6.1_composite_tiles_weekly.R` composites the condition indices beside the index.
- `step5.2` is the first part of an older script, whose scaling was replaced by the logarithm in `step5.3`.

Some folder and file names changed between two steps, because the stages ran on different systems:

| Written as | Read as |
|---|---|
| `0_ndvi_masked/` (step 1.4) | `1_landsat_ndvi_masked/` (steps 1.5, 2.2, 3.2 and 3.3) |
| `*_10am_local_AusMosaic.tif` (step 2.1) | `*_10am_local_mosaiced.tif` (steps 4.1 and 4.2) |
| `2_himawari_lst_masked/` (step 2.2) | `2_himawari_lst/` (step 2.3) |
| `3_downscaled_ndvi_ubestarfm/` (step 3.2) | `3_ubestarfm_ndvi/` (step 4.1) |
| `4_smadi_local_100m/` (step 5.2) | `4_smadi_local_whisker/` (step 5.3) |

Two properties of step 1 matter for a rerun:

- `step1.1_calculate_landsat_lst_collection1.py` starts at the second scene in the folder of each path and row, so the first Collection 1 scene of each was not processed.
- The function `split_window()` of `pylandtemp` returns no value above 329.85 K (56.7 °C). Step 1.5 fills these gaps of hot summer scenes in the same way as cloud gaps.
