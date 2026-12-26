# dSMADI design

The maintained global implementation defines condition indices from calendar-month 2.5th and 97.5th percentiles. For soil moisture (`SM`), land-surface temperature (`LST`), and vegetation (`NDVI`):

```text
rSMCI = 1 - (SM - SMq02.5) / (SMq97.5 - SMq02.5)
rTCI  =     (LST - LSTq02.5) / (LSTq97.5 - LSTq02.5)
VCI   =    (NDVI - NDVIq02.5) / (NDVIq97.5 - NDVIq02.5)

SMADIraw = rSMCI × rTCI / VCI(t + 14 days)
dSMADI   = log40(SMADIraw + 1)
```

Finite condition-index values are capped to `0.025–0.975`. A zero climatological range, a missing component, or a non-positive lagged VCI produces a missing SMADI value. The global workflow computes products at the flux footprint, 0.05° (about 5 km), and 0.001° (about 100 m) scales. High-resolution LST and NDVI are supplied by spatiotemporal fusion; soil moisture is resampled from SMAP.

Authoritative implementation pointers:

- [`08_compute_smadi.R`](../2_experimental_scripts/global_transferability/08_compute_smadi.R) contains the maintained formulas, climatologies, lag matching, raster writing, and command-line workflow.
- [`tests/test_smadi.R`](../2_experimental_scripts/global_transferability/tests/test_smadi.R) checks formulas, lag direction, clamping, grid validation, source selection, and climatology behavior.
- [`09_evaluate_transferability.R`](../2_experimental_scripts/global_transferability/09_evaluate_transferability.R) aggregates independent weekly series and evaluates the shared three-way sample.
- [`2_experimental_scripts/au/analytic_scripts/`](../2_experimental_scripts/au/analytic_scripts/) retains the Australian paper-processing variants for provenance.

This note describes the current maintained implementation. Consult the preprint and the AU reference scripts when reproducing a paper-specific historical result.
