# Global dSMADI transferability workflow

**Status: runnable with external data on NCI Gadi.**

This branch contains the maintained download, preparation, fusion, dSMADI, evaluation, plotting, audit, and PBS workflow for `CH-Oe2`, `US-Mo3`, and `CN-Dmn`. The buffered period is 2015-08-01 through 2024-03-31; climatologies and evaluation use 2016-01-01 through 2023-12-31. Vegetation condition is taken 14 days after the soil-moisture/LST date.

## Products and grids

| Variable | Moderate source | High-resolution source | Final grids |
|---|---|---|---|
| LST | MODIS MOD21A1D | Landsat 8/9 plus ubESTARFM | 0.05° and 0.001° |
| NDVI | MODIS MCD43A4 or VIIRS VNP43IA4 | Landsat 8/9 plus ubESTARFM | 0.05° and 0.001° |
| Soil moisture | SMAP SPL4SMGP | SMAP resampled to target grid | 0.05° and 0.001° |
| Net radiation | ERA5-Land hourly | Flux-tower point observations for comparison | Native point series |

The 0.05° products are derived from mandatory intermediate grids, not from 0.001° outputs. Landsat remains on its native 30 m UTM grid until final alignment.

## Experiment layout

| Path | Role |
|---|---|
| `00_*.py`–`15_*.py`, `*.R` | Ordered metadata, download, preparation, gap-fill, fusion, dSMADI, evaluation, plotting, and audit stages |
| `global_common.py`, `fusion_common.py`, `gee_products.py`, `global_helpers.R` | Shared configuration, raster, Earth Engine, fusion, and R helpers |
| `workflow_config.yaml` | Dates, external roots, products, QA policies, grids, fusion parameters, and site settings |
| `config/` | Small site and emissivity metadata |
| `pbs/` | Explicit Gadi resource requests and stage wrappers |
| `tests/` | Python and R unit/regression checks |
| `docs/operations/` | Submission graph, restart notes, and current SG/LST handover |
| [`../../3_figure_scripts/global_transferability/`](../../3_figure_scripts/global_transferability/) | Global figure and reference-layer scripts |

## External data layout

The configured roots are:

```text
/scratch/os22/yy4778/agri_drought/global
├── raw/                  Restartable downloads
├── prepared/             Harmonized tower and Landsat inputs
├── fused_gapfilled/      Gap-fill-supported high-resolution fusion
├── fused_masked/         Fusion with the original moderate-data mask reapplied
├── fusion_models/        Cached fitted models
├── indices/              Condition-index and dSMADI rasters
├── inventory/            Atomic stage inventories and audit inputs
├── quarantine/           Isolated invalid or superseded products
└── validation/           Pilot and restart validation products

/g/data/ym05/agri_drought/global_transferability   Durable results and provenance
/g/data/ym05/agri_drought/figures/global_transferability
                                                    Durable generated figures
```

The existing scratch tree is useful: production stages validate and skip complete products, so it can prevent unnecessary re-download and recomputation. It is purgeable and must not be the sole copy of final results or provenance.

## Prerequisites

- authenticated Google Earth Engine access for project `yiyu-research`;
- Python environment `/g/data/yx97/softwares/geo_env` with the packages named in script headers;
- R 4.5 with `yaml` and `terra`;
- maintained ubESTARFM source at `/g/data/ym05/github/yuyi13/ubESTARFM/python/src`;
- access to `gdata/ym05`, `gdata/yx97`, and `scratch/os22` on Gadi;
- external emissivity and flux archives named in `workflow_config.yaml`.

Review `workflow_config.yaml` before running from a different checkout. Code and metadata paths point to this repository; data roots remain outside Git.

## Validate inside a PBS allocation

From the repository root:

```bash
cd 2_experimental_scripts/global_transferability

/g/data/yx97/softwares/geo_env/bin/python 00_validate_metadata.py

PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 \
  /g/data/yx97/softwares/geo_env/bin/python -m pytest -q tests

/apps/R/4.5.0/bin/Rscript tests/test_smadi.R
/apps/R/4.5.0/bin/Rscript tests/test_evaluation.R
/apps/R/4.5.0/bin/Rscript tests/test_plot_transferability.R

for script in pbs/*.pbs; do
  bash -n "${script}"
done
```

These tests exercise maintained code without running the full scientific archive. Full fusion and dSMADI production are HPC workloads and must use the supplied PBS resources.

## Processing order

1. Validate metadata.
2. Download FLUXNET and ERA5-Land net radiation.
3. Download raster products from Earth Engine.
4. Audit raw coverage.
5. Prepare flux and Landsat inputs.
6. Gap-fill fusion support series and audit them.
7. Fuse LST once and NDVI for both MODIS and VIIRS sources.
8. Compute flux-footprint, 5 km, and 100 m dSMADI.
9. Evaluate shared-sample weekly correlations.
10. Plot and run final audits.

Before any `qsub`, create the external log directory if needed:

```bash
mkdir -p /g/data/ym05/agri_drought/global_transferability/logs
```

Then use the PBS wrappers from the repository root, for example:

```bash
qsub -v 'SITE_ID=US-Mo3,PRODUCT=modis_lst' \
  2_experimental_scripts/global_transferability/pbs/download_gee.pbs

qsub -v 'NDVI_SOURCE=modis' \
  2_experimental_scripts/global_transferability/pbs/evaluate.pbs
```

Do not submit the complete dependency graph blindly. Follow [`docs/operations/gadi-submission-plan.md`](docs/operations/gadi-submission-plan.md), inspect the Wave 1 audit, and only then start fusion. All production scripts are designed for safe reruns; use `--overwrite` only when replacement is intentional.

## Current scientific caveats

- MCD43A4 and VNP43IA4 retain full and magnitude BRDF inversions; snow is retained and must be acknowledged in interpretation.
- Gap filling recovers coverage but is not, by itself, evidence of unbiased values or preserved extremes. See [`docs/operations/lst-rtci-sg-handover.md`](docs/operations/lst-rtci-sg-handover.md).
- Evaluation reports correlation on one shared complete-case weekly sample for flux footprint versus 5 km, flux footprint versus 100 m, and 5 km versus 100 m.
- Final scientific products remain external to this repository.
