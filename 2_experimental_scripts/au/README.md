# Australian dSMADI experiments

**Status: reference-only paper workflow**, except for the tested `flux_esi_pipeline/` subworkflow.

This branch preserves the Australian processing sequence used for continental, local, OzFlux, ECOSTRESS, and attribution analyses. It was imported from `/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/analytic_scripts` and deliberately retains scientific stage prefixes and original institutional paths. The large source data and historical compute environments are not redistributed, so there is no supported one-command reproduction claim.

## Contents

| Path | Role |
|---|---|
| `analytic_scripts/` | Numbered data preparation, condition-index, fusion, dSMADI, validation, correlation, and attribution scripts |
| `functions/` | Shared plotting and relative-importance helpers |
| `pbs/` | Historical scheduler wrappers for AU data acquisition |
| `tests/` | Focused MODIS/VIIRS downloader and comparison checks |
| `flux_esi_pipeline/` | Tested Python ET/PET flux-validation subworkflow |
| `docs/` | Flux-tower methods and coding notes |
| [`../../0_ancillary/au/`](../../0_ancillary/au/) | Australian site table and study-area raster |

## Scientific sequence

The numeric script prefixes encode the original processing order:

1. `0_*`: prepare conditioning inputs, site metadata, emissivity, local-time LST, and OzFlux data.
2. `1_*`: calculate Australian condition indices and baseline SMADI; crop and project remote-sensing inputs.
3. `2_*`: calculate anomalies and extract illustrative spatial/time-series cases.
4. `3_*`: fuse Himawari/MODIS/VIIRS/Landsat LST and NDVI inputs.
5. `4_*` and `5_*`: calculate and extract local/Yanco multi-scale dSMADI products.
6. `6_*`: prepare and compare ECOSTRESS ESI.
7. `7_*`: calculate temporal and spatial correlations and variability.
8. `8_*`: run sensor comparisons, sensitivity checks, and relative-importance analyses.

## What can be run

The reference scripts can be inspected and parsed, but most cannot run unchanged outside the original data layout. Review each header and its hard-coded inputs before use. Do not bulk-replace scientific paths without checking that the replacement data have the same product, grid, temporal support, units, and QA policy.

The flux pipeline has a smaller maintained interface:

```bash
cd 2_experimental_scripts/au/flux_esi_pipeline
PYTHONPATH=src python -m pytest -q tests
PYTHONPATH=src python scripts/run_flux_esi_pipeline.py \
  --config config/flux_esi_default.yml \
  --sources all
```

It still requires external OzFlux/FLUXNET archives and existing dSMADI extracts. Outputs default to `/scratch/os22/yy4778/agri_drought/flux_esi_pipeline/outputs`.

## Provenance boundary

Scheduler logs, caches, generated outputs, and the source tree's `archive/` directory were not imported. The mapping and exclusions are recorded in [`../../docs/migration/repository-layout.md`](../../docs/migration/repository-layout.md).
