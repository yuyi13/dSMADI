# Repository layout migration

Date: 2026-08-25

The repository began as a documentation-only scaffold. This refactor imported the available scientific code and separated the Australian paper workflow from the global transferability experiment.

## Source-to-target mapping

| Previous source | Repository target | Treatment |
|---|---|---|
| `/g/data/ym05/agri_drought/code/analytic_scripts/*.{R,py,sh}` | `2_experimental_scripts/au/analytic_scripts/` | Imported as reference-only AU stages; script headers added without normalizing scientific paths |
| `/g/data/ym05/agri_drought/code/functions/*.R` | `2_experimental_scripts/au/functions/` | Imported AU helpers |
| `/g/data/ym05/agri_drought/code/pbs/` | `2_experimental_scripts/au/pbs/` | Imported historical AU scheduler wrappers |
| `/g/data/ym05/agri_drought/code/tests/` | `2_experimental_scripts/au/tests/` | Imported focused AU checks |
| `/g/data/ym05/agri_drought/code/flux_experiments/flux_esi_pipeline/` | `2_experimental_scripts/au/flux_esi_pipeline/` | Imported tested flux-validation subworkflow; caches excluded |
| `/g/data/ym05/agri_drought/code/analytic_scripts/0_study_sites.csv` | `0_ancillary/au/0_study_sites.csv` | Imported small site metadata |
| `/g/data/ym05/agri_drought/code/analytic_scripts/study_area.tif` | `0_ancillary/au/study_area.tif` | Imported small study mask |
| `/g/data/ym05/agri_drought/code/figure_scripts/` | `3_figure_scripts/au/` | Imported AU paper-figure scripts |
| `/g/data/ym05/agri_drought/code/global/` production scripts/config/PBS/tests | `2_experimental_scripts/global_transferability/` | Imported maintained workflow; code, test, and PBS paths updated to the new experiment root |
| `/g/data/ym05/agri_drought/code/global/figure_scripts/` | `3_figure_scripts/global_transferability/` | Imported and rewired to the maintained global code root |
| Global operational Markdown notes | `2_experimental_scripts/global_transferability/docs/operations/` | Retained as runbooks and handover documentation |
| `docs/superpowers/` scaffold records | `docs/history/scaffold/` | Moved to an explicit historical boundary with Git-aware renames |

## Intentionally external or omitted

- `/scratch/os22/yy4778/agri_drought/**` is purgeable processing state. It remains useful for restartable global processing but is not copied into Git.
- `/g/data/ym05/agri_drought/global_transferability/**` and `/g/data/ym05/agri_drought/figures/global_transferability/**` remain durable generated outputs outside the source repository.
- Source `logs/`, scheduler outputs, `.pytest_cache/`, `__pycache__/`, and Numba caches are generated artifacts and were excluded.
- `/g/data/ym05/agri_drought/code/archive/` contains superseded exploratory AU scripts. It was not imported because the current AU reference scripts already preserve the paper-processing surface and the archive has no maintained entry point.
- Large satellite, reanalysis, flux, emissivity, and derived raster archives remain external.

## Compatibility notes

- The global `workflow_config.yaml`, R `source()` calls, tests, PBS wrappers, and figure references now use `/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability`.
- Global figure code now lives under `3_figure_scripts/global_transferability`; Python download helpers resolve the maintained global workflow relative to the repository root.
- AU scientific paths were not rewritten because their inputs encode historical product and environment assumptions. The AU branch is explicitly reference-only.
- The previous scaffold placeholders have been replaced by status-specific documentation and runnable validation commands.
