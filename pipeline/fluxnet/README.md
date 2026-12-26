# Flux-tower ET/PET workflow

**Status: runnable with external data.** This tested subworkflow derives
tower-based ecosystem evaporative stress metrics for the AU validation and
the three global-extension FLUXNET sites.

This workflow derives tower-based ecosystem evaporative stress metrics for the reviewer-requested flux validation.

Primary output metric:

```text
ET_i (mm) = LE_i * delta_t_i / lambda(Ta_i)
lambda(Ta) = (2.501 - 0.002361 * Ta) * 10^6 J kg-1
ET/PET = sum(ET_i) / sum(PET_i)
```

PET is daily FAO-56 Penman-Monteith reference ET. The workflow writes daily values and trailing 1-, 7-, 14-, and 30-day windows using ratios of sums. OzFlux L3 files are read from `/g/data/yx97/FLUXNET/OzFlux/L3`; the three global-extension FLUXNET archives are read from scratch.

Run from this directory:

```bash
PYTHONPATH=src python -m pytest -q tests
PYTHONPATH=src python scripts/run_flux_esi_pipeline.py \
  --config config/flux_esi_default.yml \
  --sources all
```

Outputs default to `/scratch/os22/yy4778/agri_drought/flux_esi_pipeline/outputs`.
Scratch outputs are purgeable; promote final tables and provenance to
persistent project storage when they become publication artifacts.
