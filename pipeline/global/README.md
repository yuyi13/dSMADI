# Global pipeline

**Status: Runnable with external data.** This workflow calculates SMADI at 5 km and dSMADI at 100 m around any site on land, from public satellite archives in Google Earth Engine. A new site needs its coordinates, and one command runs all steps. The paper used the workflow for three FLUXNET sites of the northern hemisphere, which are the examples in the site table.

The [pipeline overview](../README.md) defines the index and compares this workflow with the Australian one.

## What each scale needs

| Scale | Result for a box of 1° × 1°, 2016–2023 | Needs | Downloads of one site |
|---|---|---|---|
| `moderate` | Daily SMADI at 5 km | An Earth Engine account, [free for non-commercial use](https://developers.google.com/earth-engine/guides/noncommercial_tiers) within a monthly quota; a laptop | 3,166 days of three products: 3 to 4 hours, 1 GB |
| `highres` | Also daily dSMADI at 100 m | Also a clone of [ubESTARFM](https://github.com/yuyi13/ubESTARFM); a cluster or a large workstation | Also about 200 Landsat scenes: 4 to 5 hours, 4 GB |
| `tower` | Also the evaluation at a flux tower | Also the archive of the tower from the [FLUXNET pipeline](../fluxnet/) | Also daily ERA5-Land net radiation at the tower |

The times come from a test with a few days of each product in December 2026, and they depend on the connection.

## Quick start

All commands run from the root of the repository. Install the packages and log in to Earth Engine once:

```bash
python -m pip install -r pipeline/requirements.txt
earthengine authenticate
```

Copy the paths file and fill in three output folders and the Google Cloud project that you registered for Earth Engine:

```bash
cp pipeline/global/config/paths.example.yaml pipeline/global/config/paths.yaml
```

Add your site and calculate its SMADI at 5 km:

```bash
python pipeline/global/step1.1_prepare_site_table.py --site-id Narrabri --lat -30.27 --lon 149.80
python pipeline/global/run_site.py --site-id Narrabri
```

The daily maps are in `indices/moderate/modis/Narrabri/smadi_log/` of the folder that you named as `scratch_root`, as GeoTIFF files with values from 0 to 1. `rsmci/`, `rtci/` and `vci_lagged/` beside it hold the three components.

`run_site.py` first checks that everything a scale needs is there. It then prints and runs one step after the other and stops at the first one that fails. Finished results are kept, so the same command continues a run that stopped.

| Option | Meaning |
|---|---|
| `--scale` | `moderate` (default), `highres` or `tower`; each scale includes the ones before it |
| `--ndvi-source` | `modis` (default) or `viirs` |
| `--stage` | Only some of the stages `download`, `prepare`, `fill`, `fuse`, `index`, `evaluate` and `audit` |
| `--emissivity` | One broadband emissivity for a tower without monthly values |
| `--overwrite` | Calculates existing results again |
| `--dry-run` | Prints the steps without running them; needs no paths file |

## Sites

`config/sites.csv` holds one row per site. Step 1.1 adds a row from the coordinates and completes it:

| Column | Meaning | Needed for |
|---|---|---|
| `site_id`, `site_name` | Short ID of letters, digits and hyphens, and a name | All scales |
| `lat`, `lon` | Position in decimal degrees | All scales |
| `min_lon`, `min_lat`, `max_lon`, `max_lat` | Box of 1° × 1°; step 1.1 centres it on the site, rounded to 0.1° | All scales |
| `landsat_path`, `landsat_row` | Step 1.1 takes the Landsat path and row that covers most of the box and is observed regularly | `highres`, `tower` |
| `utc_offset_hours` | Standard time of the tower minus UTC, from the option `--utc-offset-hours` | `tower` |

You can also edit the table by hand; step 1.1 without options checks all rows. The box must not cross the 180° meridian.

## dSMADI at 100 m

Clone ubESTARFM, enter the folder as `ubestarfm_repo` in the paths file, and choose the scale `highres`:

```bash
git clone https://github.com/yuyi13/ubESTARFM.git
python pipeline/global/run_site.py --site-id Narrabri --scale highres
```

The gap filling and the fusion of 3,166 days with 1000 × 1000 values each need several cores for many hours, so the scale is meant for a [cluster](#on-a-cluster).

## Evaluation at a flux tower

Download the archive of the tower with the FLUXNET pipeline, and choose the scale `tower`:

```bash
python pipeline/fluxnet/step1.1_download_fluxnet.py --sites US-Mo3 --start-year 2016 --end-year 2023
python pipeline/global/run_site.py --site-id US-Mo3 --scale tower
```

The tower LST follows from the longwave radiation and the emissivity of the surface. `config/emissivity_monthly.csv` holds the monthly emissivity of the three sites of the paper. For another tower, add twelve rows, name a folder with emissivity rasters in the paths file, or give one value with `--emissivity 0.97`.

### The sites of the paper

| Site | Place | Köppen–Geiger class | Box | Landsat |
|---|---|---|---|---|
| CH-Oe2 | Oensingen, Switzerland | Cfb | 7.2–8.2° E, 46.8–47.8° N | 195/027 |
| US-Mo3 | Missouri, United States | Cfa | 92.6–91.6° W, 38.7–39.7° N | 025/033 |
| CN-Dmn | Daman, China | BWk | 99.9–100.9° E, 38.4–39.4° N | 133/033 |

When all towers of the table are complete, steps 6.1 and 6.2 without a site evaluate and plot them together, as in the paper:

```bash
Rscript pipeline/global/step6.1_evaluate_at_towers.R
Rscript pipeline/global/step6.2_plot_evaluation.R
```

## Steps

`run_site.py` runs these steps, and each can also be started alone. The first digit is the number of the stage. `<work>`, `<results>` and `<figures>` stand for the output folders `scratch_root`, `result_root` and `figure_root`.

| Step | Script | What it does | Writes to |
|---|---|---|---|
| 1.1 | `step1.1_prepare_site_table.py` | Adds a site, completes its row and checks the table | `config/sites.csv` |
| 1.2 | `step1.2_download_satellite_inputs.py` | Downloads MODIS LST, MODIS or VIIRS NDVI, SMAP soil moisture or Landsat scenes from Earth Engine | `<work>/raw/gee/` |
| 1.3 | `step1.3_download_era5_net_radiation.py` | Downloads the ERA5-Land net radiation at the tower | `<work>/raw/gee/era5_netrad/` |
| 2.1 | `step2.1_audit_raw_data.py` | Checks that the downloads are complete | `<work>/inventory/` |
| 2.2 | `step2.2_audit_landsat_selection.py` | Counts the Landsat scenes and compares the sites of the paper with their record | Screen |
| 2.3 | `step2.3_prepare_tower_data.py` | Extracts daily soil moisture, LST and fluxes from the tower records | `<work>/prepared/fluxnet/` |
| 2.4 | `step2.4_prepare_landsat.py` | Derives Landsat NDVI and LST and aligns them with the 100 m grid | `<work>/prepared/landsat/` |
| 3.1 | `step3.1_fill_temporal_gaps.py` | Fills gaps in time, at 5 km for the index or at 100 m for the fusion | `<work>/prepared/smadi_inputs/`, `<work>/prepared/fusion_inputs/` |
| 3.2 | `step3.2_audit_index_inputs.py` | Checks the gap-filled 5 km series | `<results>/` |
| 4.1 | `step4.1_fuse_lst_ndvi.py` | Fuses Landsat with the daily coarse images to daily 100 m LST or NDVI | `<work>/fused_gapfilled/`, `<work>/fused_masked/`, `<work>/fusion_models/` |
| 5.1 | `step5.1_calculate_smadi.R` | Calculates the monthly bounds, the condition indices and the index at 5 km, at 100 m and at the tower | `<work>/indices/`, `<results>/tower/` |
| 6.1 | `step6.1_evaluate_at_towers.R` | Correlates the weekly index between the tower, 5 km and 100 m | `<results>/evaluation/` |
| 6.2 | `step6.2_plot_evaluation.R` | Plots the weekly series, maps of the driest months and the evaporative stress at the towers | `<figures>/` |
| 7.1 | `step7.1_audit_outputs.py` | Checks the index files and everything behind them and records their provenance | `<results>/` |

Steps 1.2 to 5.1 also write inventories with one row per date or scene, most of them to `<work>/inventory/`. The audits (steps 2.1, 2.2, 3.2 and 7.1) print every failed check and then end with exit status 1. Shared code is in `functions/`.

## Settings

`workflow_config.yaml` holds the dates, products, quality rules, grids and fusion parameters, which are the same for every site. Entries marked `[record]` describe choices that are fixed in the code, so a change of such an entry has no effect.

For another period, change the four dates in this file. The bounds of the index are calculated from the analysis period, which should therefore cover several years. The downloads start five months earlier and end three months later, so that gap filling, fusion and the vegetation lag have data on both sides.

A paths file at another place works as well when the environment variable `DSMADI_PATHS` holds its full path.

### Software

- Python 3.12 with the packages of [`pipeline/requirements.txt`](../requirements.txt).
- R 4.5 with terra and yaml from the stage `index` on. Step 6.2 also needs R with cairo support and the font Arial.
- Git and a clone of [ubESTARFM](https://github.com/yuyi13/ubESTARFM) for dSMADI at 100 m. The results of the paper were made with commit `171cfbd`.

## On a cluster

`pbs/run_site.pbs` runs one or more stages as a PBS job. You give the project, the storage and the resources when you submit it:

```bash
qsub -P <project> -l storage=<storage>,ncpus=8,mem=64GB,walltime=12:00:00 \
  -v SITE_ID=US-Mo3,SCALE=highres,STAGE=fill,DSMADI_SETUP=<setup file> \
  pipeline/global/pbs/run_site.pbs
```

`DSMADI_SETUP` names an optional shell file that the job reads first, for example with module loads, `DSMADI_PYTHON` and `DSMADI_RSCRIPT`. `STAGE` takes several stages in quotation marks. The jobs for the three sites asked for these resources:

| Stage | Cores and memory | Time |
|---|---|---|
| `download` | 1 core, 8 GB, on a queue with internet access | Up to 5 hours per product |
| `prepare` | 4 cores, 32 GB | Up to 24 hours |
| `fill` | 8 cores, 64 GB | Up to 1.5 hours per 100 m series |
| `fuse` | 25 cores, 64 GB | Up to 4.5 hours for LST or NDVI |
| `index` | 1 core, 48 GB | Up to 3.25 hours |
| `evaluate` | 4 cores, 16 GB | Up to 45 minutes |
| `audit` | 1 core, 12 GB | Up to 2.5 hours |

All three sites at the scale `tower` with both NDVI products filled about 600 GB, of which the cached fusion models took about 230 GB and the indices about 180 GB.

## Tests

```bash
python -m pytest pipeline/global/tests
for TEST in pipeline/global/tests/test_*.R; do Rscript "$TEST"; done
```

The tests need no data, no paths file and no Earth Engine login. One of them adds a synthetic site, runs the 5 km index from the downloads to the audit, and compares the maps with an independent calculation. Three tests need ubESTARFM; they are skipped unless the environment variable `UBESTARFM_REPO` names a clone of it.

## Notes

### Quality rules

- MODIS LST (MOD21A1D) keeps the values whose mandatory quality flag is 0 or 1.
- MODIS NDVI (MCD43A4) and VIIRS NDVI (VNP43IA4) keep full and magnitude inversions of the reflectance model. Values over snow are kept, so low NDVI in winter can mean snow.
- SMAP Level 4 and the towers are read at 10:00 local solar time. SMAP uses the nearest three-hourly image, and a tower record must lie within 30 minutes.
- Landsat 8 and 9 keep the values without fill, cloud, cirrus, cloud shadow or snow in `QA_PIXEL`. Each site uses one Landsat path and row.

### Lag of 14 days

VCI is taken 14 days after soil moisture and LST (`dates.vci_lag_days`), because the vegetation responds with a delay. The index of a day can therefore be calculated two weeks later at the earliest.

### Gap filling

Step 3.1 fits a quadratic curve to the valid values of one location in a moving window of days, and fills the day in the centre of the window when it has no value. The windows have 31 days for MODIS and 17 days for VIIRS, with at least five values, and 91 days for Landsat, with at least three values. Observed values stay as they are.

A gap stays open in these cases:

- the window holds too few values, or none before or none after the gap;
- the gap lies within half a window of the start or the end of the series;
- the estimate falls outside 250–350 K for LST or −1 to 1 for NDVI;
- for MODIS LST, a daily file is missing in the window. MOD21A1D has no file for 21 days (19–27 February 2016 and 11–22 October 2022).

Gap filling raises the mean coverage of the 5 km MODIS LST in 2016–2023 from 32% to 81% at CH-Oe2, from 37% to 93% at US-Mo3 and from 53% to 98% at CN-Dmn. It does not guarantee the accuracy of the filled values. They have not been compared with withheld observations, and short extremes below clouds can be smoothed away. The masks beside the gap-filled files mark the observed values, and `fused_masked/` holds the fused images where the coarse sensor had an observation.

### Fusion

Landsat scenes that are at least 80% clear before gap filling serve as reference pairs, and every day with a coarse image between two pairs is fused. Days outside the first and the last pair have no 100 m image. For CH-Oe2 the last pair is in September 2023, so its dSMADI ends on 14 September 2023.

### Evaluation

Step 6.1 compares weekly medians. All correlations of a site use the same weeks, those with a value at the tower, at 5 km and at 100 m. The tower index combines soil moisture and LST of the tower with the fused 100 m NDVI at the tower, so it shares its vegetation term with dSMADI.

### Run a step again

Steps 1.2 to 4.1 check existing files and skip the valid ones. Step 5.1 keeps every existing raster without a check. After a change of an input or a setting, run the stages that depend on it with `--overwrite`. The remaining steps always write their files anew.

### Tested so far

The paper ran the workflow for its three sites, with one job template per step. The site table and `run_site.py` came later (December 2026). They were tested with synthetic data for the 5 km index and with short downloads for a site near Narrabri, Australia. A complete run for a new site and a rerun of the three sites are still to be done.

### Citing the data

`inventory_fluxnet.csv` of the FLUXNET pipeline gives the citation of each tower archive. Cite them, and the satellite products that you download, when you use the results.
