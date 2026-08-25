# Handover: LST/rTCI gaps and the current SG filter

Date: 2026-08-23

## Purpose

This note defines the current LST gap-filling contract and the next checks
needed to determine why gaps remain in rTCI. The present inventories measure
coverage gain; they do **not** yet validate the accuracy of filled LST values.

## Processing path

1. [`gee_products.py`](../../gee_products.py) reads daily MOD21A1D LST. A pixel is
   retained when MOD21 `QC` bits 0–1 are 0 or 1
   (`QC.bitwiseAnd(3).lte(1)`). Other pixels enter the local workflow as NA.
2. [`06_gapfill_fusion_inputs.py`](../../06_gapfill_fusion_inputs.py) applies the
   pixel-wise SG-style gap filler at 0.05 degrees for moderate SMADI and at
   0.001 degrees for fusion support. The numerical implementation is in
   [`fusion_common.py`](../../fusion_common.py).
3. Moderate rTCI uses the 0.05-degree SG-filled MODIS LST directly.
   High-resolution rTCI uses `fused_gapfilled/lst`, for which both SG-filled
   MODIS LST and SG-filled Landsat LST are upstream inputs to
   [`07_fuse.py`](../../07_fuse.py).
4. [`08_compute_smadi.R`](../../08_compute_smadi.R) computes

   `rTCI = (LST - monthly LST q2.5) / (monthly LST q97.5 - monthly LST q2.5)`

   and caps finite rTCI values to 0.025–0.975. It does not turn finite values
   outside those index bounds into NA. rTCI remains NA when LST or a monthly
   quantile is NA, or when the quantile denominator is zero.

## Exact current SG behaviour

The implementation is more precisely a **local quadratic gap filler** than a
conventional SG smoother:

- Daily MODIS LST uses a centred 17-calendar-day window (day −8 to day +8),
  polynomial order 2, and at least five finite samples in total.
- At least one valid sample must occur before and one after the centre. The
  rule is not “five samples on each side.”
- For each missing centre pixel, all valid samples receive equal weight in
  `LST = a + b * day_offset + c * day_offset^2`; the estimate is the fitted
  intercept `a` at day offset zero.
- A finite centre observation is copied exactly and is never smoothed or
  replaced.
- Source values outside 250–350 K are treated as NA before fitting. A fitted
  value outside 250–350 K, a non-finite estimate, or a singular quadratic fit
  is rejected and left as NA; estimates are not clipped to this range.
- No extrapolation is allowed. The first and last eight available daily
  records are copied without filling.
- A daily window is constructed only if files exist for all 17 calendar
  dates. If any date file is absent, nearby centres without a complete window
  are copied without filling (`incomplete_window_copied`). An absent centre
  date has no SG output at all.
- The same function fills Landsat LST, but with five acquisition-ordered
  scenes, their actual elapsed-day offsets, at least three valid samples, and
  observations on both sides.
- Each output has a paired `raw_mask` raster. Inventories record raw and filled
  valid fractions, filled-pixel counts, physical-range rejections, window
  status, and processing version.

The relevant configuration is in [`workflow_config.yaml`](../../workflow_config.yaml)
under `fusion.sg`; the behaviour is unit-tested in
[`tests/test_gapfill_fusion.py`](../../tests/test_gapfill_fusion.py).

## Current coverage evidence

The current 0.05-degree MODIS-LST inventories contain 3,145 source dates per
site over 2015-08-01–2024-03-31. Twenty-one expected daily files are absent at
all sites: 2016-02-19–2016-02-27 and 2022-10-11–2022-10-22.

| Site | Empty raw dates | Empty after SG | Median raw valid fraction | Median after SG | Dates with pixels added |
|---|---:|---:|---:|---:|---:|
| CH-Oe2 | 623 | 60 | 0.138 | 0.688 | 2,813 |
| US-Mo3 | 833 | 114 | 0.217 | 0.927 | 2,660 |
| CN-Dmn | 339 | 6 | 0.603 | 0.990 | 2,915 |

These results show substantial coverage recovery. They do not show whether
the quadratic estimates are unbiased or preserve heat extremes. The source
inventories are under
`/scratch/os22/yy4778/agri_drought/global/inventory/smadi_inputs`; fusion-scale
inventories are under `.../inventory/gapfill`.

## Investigation to perform next

1. **Attribute every rTCI gap.** For each site/date/pixel, classify it as:
   missing MOD21 file; MOD21 QA-masked/out-of-range LST; incomplete or
   unsupported SG window; absent/unsupported fusion output; missing monthly
   quantile; or zero climatology range. Report moderate and high-resolution
   products separately.
2. **Measure coverage, then accuracy.** Retain the existing inventory coverage
   metrics. For accuracy, hide a stratified sample of genuinely observed
   centre LST pixels, run the same centre fit without them, and compare the
   estimates with the withheld values using fill rate, bias, MAE, RMSE, and
   correlation by site and month. Stratify by number and temporal spacing of
   supporting observations. The production function cannot perform this test
   directly because it deliberately preserves observed centres.
3. **Check scientific behaviour.** Compare the current method with at least
   linear interpolation and no filling, and inspect errors on hot/cold tails.
   Propagate withheld LST estimates through fixed monthly quantiles to measure
   rTCI error and changes in the 0.025/0.975 capped fractions.
4. **Production decision after the pilots.** On 2026-08-23, the approved MODIS
   LST and NDVI contract changed to SG31/minimum five, and Landsat LST and NDVI
   changed to a centered ±45-day SG3M/minimum-three contract. VIIRS NDVI keeps
   SG17/minimum five. A larger filled fraction is still not itself an accuracy
   result; use the holdout design above for accuracy claims.

Useful contract checks:

```bash
/g/data/yx97/softwares/geo_env/bin/python -m pytest \
  /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/tests/test_gapfill_fusion.py

/g/data/yx97/softwares/geo_env/bin/python \
  /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/15_audit_smadi_inputs.py \
  --ndvi-source modis
```
