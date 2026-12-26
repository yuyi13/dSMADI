# dSMADI demonstration

**Status: Runnable.** The demo has two steps. Step 1 calculates the dSMADI of one week from its daily inputs. Step 2 plots the monthly dSMADI of one year, which is saved in this repository. Both show the Coleambally Irrigation Area (CIA) in south-eastern Australia.

```bash
Rscript demo/demo.R
```

Run the command from any folder; the script finds the repository from its own path. It needs R with `terra` (tested with R 4.5) and no network, and it takes a few seconds. When the package is missing, the script stops and prints the `install.packages()` call; it installs nothing by itself. `demo.R` holds the two steps, and `plot_utils.R` the functions that draw their figures.

## Step 1: calculate the dSMADI of one week

The week is 27 September to 3 October 2019, in a window of 10 × 10 km around the CIA. Fig. 10 of the paper shows the same week and window.

1. The daily S-GRAFS soil moisture is resampled from 1 km to the 100 m grid.
2. Each daily value is placed between the 2.5th and the 97.5th percentile of its location and calendar month (2016–2023). This gives the reversed soil moisture condition index (rSMCI), the reversed temperature condition index (rTCI) and the vegetation condition index (VCI), each limited to 0.025–0.975. The VCI is that of 14 days later, because vegetation responds to drought with a delay.
3. The three indices combine to the daily dSMADI, log₄₀(rSMCI × rTCI / VCI + 1), and the week is the median of its valid days.
4. The result is compared with the released dataset. The script stops with an error when a value differs by more than 0.00001. In December 2026 the largest difference was 0.00000006, which is the rounding of 32-bit numbers.
5. The week is plotted as a map. The dashed square marks the CIA (4 × 4 km), the area of step 2.

The calculation follows steps 4.2, 5.2, 5.3 and 6.1 of the [Australian pipeline](../pipeline/australia/). The fused land surface temperature (LST) and NDVI, and the monthly percentiles, come from earlier steps.

## Step 2: plot the dSMADI time series

The script reads the 12 monthly composites of the CIA from July 2019 to June 2020, prints the median of each month and plots the maps side by side. The maps are an extract of the released dataset, and they are the row of dSMADI in Fig. 7 of the paper. This step calculates no index.

The median rises from 0.11 in July 2019 to 0.84 in November, stays above 0.7 until January, and falls to 0.05 in April 2020. Fields with green vegetation keep lower values in summer.

## Inputs

| Step | File | Content |
|---|---|---|
| 1 | [`ancillary/demo_coleambally/`](../ancillary/README.md#inputs-of-the-demo) | Daily inputs of the week, and the monthly bounds |
| 1 | `demo/reference/dsmadi_weekly_100m_20190927.tif` | The same week and window of the released dataset, version 1.0.0 ([doi:10.5281/zenodo.22622492](https://doi.org/10.5281/zenodo.22622492), file `dSMADI_AU_YNC_100m_weekly_2016-2023.nc`) |
| 2 | [`scripts/figures/source_data/fig07_dsmadi_100m.tif`](../scripts/figures/source_data/README.md) | Monthly dSMADI of the CIA from the released dataset, the source data of Fig. 7 |

## Outputs (`demo/outputs/`, ignored by Git)

| Step | File | Content |
|---|---|---|
| 1 | `dsmadi_weekly_100m_20190927.tif` | Weekly dSMADI, 100 × 100 values at 100 m |
| 1 | `fig_demo_step1_weekly_dsmadi.png` | Map of the week |
| 2 | `fig_demo_step2_monthly_dsmadi.png` | Time series of the 12 monthly maps |
