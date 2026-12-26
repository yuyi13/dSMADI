# Figure and table scripts

**Status: Runnable.** One file per figure of the paper and its supplement, and one script for the seven tables of the supplement. Each R script reads only [`source_data/`](source_data/) and, for outlines, [`ancillary/`](../../ancillary/); it writes `outputs/fig<number>_<name>.png` or `outputs/tabS<number>_<name>.csv`, which Git ignores. No script needs the processing store or a network connection.

```bash
Rscript scripts/figures/fig05_smadi_spei_correlation_maps.R         # one figure
for f in scripts/figures/fig[0-9A-DS]*.R; do Rscript "$f"; done    # every scripted figure
Rscript scripts/figures/tabS01_S07_supplement_tables.R             # Tables S1 to S7
```

The scripts need R (tested with 4.5) and the packages listed below. Each finishes within a few seconds. Text is set in Arial, or in the default sans serif font where Arial is missing.

| Fig. | File | Packages | Note |
|---|---|---|---|
| 1 | `fig01_study_area.R` | `terra` | Draws both parts of the figure; the Robinson map needs PROJ support in `terra` |
| 2 | `fig02_experimental_design.pptx` | – | Editable PowerPoint source |
| 3 | `fig03_log_transformation.R` | base R | No source data; the braces, arrows and labels added on the slide are drawn in R |
| 4 | `fig04_monthly_smadi_maps.R` | `terra` | 96 maps |
| 5 | `fig05_smadi_spei_correlation_maps.R` | `terra`, `viridisLite` | The medians labelled WSZ are those of the bounding box of the zone, as in the paper |
| 6 | `fig06_spei_smadi_dsmadi_examples.R` | `terra` | The SPEI-12 maps show August to October 2019 under the printed labels Sep, Oct and Nov 2019, as in the paper |
| 7 | `fig07_cia_monthly_components.R` | `terra` | The rows labelled VCI lag show the VCI of the same month, as in the paper |
| 8 | `fig08_spatial_variability_rainclouds.R` | base R | Draws finished density outlines, box statistics and the bundled point sample |
| 9 | `fig09_bivariate_climatology_maps.R` | `terra` | Drawn from the joint classes; their value limits are in `fig09_class_limits.csv` |
| 10 | `fig10_dsmadi_esi_spring_maps.R` | `terra` | The colours of each panel span the range of its own cells, as in the paper, so the 0–1 colour bars hold approximately; the ranges are in `fig10_panel_limits.csv` |
| 11 | `fig11_spatial_correlation_by_class.R` | base R | The panel titles and axis titles of the slide are drawn in R |
| 12 | `fig12_smadi_time_series.R` | base R | Computes the printed R (Pearson) and N from the weekly values |
| 13 | `fig13_smadi_tower_esi_time_series.R` | base R | Computes the printed R (signed Spearman) and N from the weekly values |
| 14 | `fig14_relative_importance_australia.R` | `terra` | The map, the ternary legend and the histograms are drawn in one script |
| 15 | `fig15_relative_importance_tiles.R` | base R | Draws finished histogram counts |
| 16 | `fig16_relative_importance_towers.R` | base R | Repeats the variance decomposition with `scripts/analysis/functions/rel_imp_deterministic.R` |
| 17 | `fig17_footprint_illustration.R` | `terra` | Background: contains modified Copernicus Sentinel data 2024. The tower and the north arrow are drawn as simple shapes. Prints the number of highlighted 100 m cells (72) |
| 18 | `fig18_northern_drought_propagation.R` | `terra` | Computes the printed R (Pearson) and N from the weekly values |
| A1 | `figA1_northern_site_context.R` | `terra` |  |
| B1 | `figB1_lst_local_solar_time.R` | `terra`, `viridisLite` | Panel (b) is computed from the longitude |
| C1 | `figC1_cia_ndvi_vwi_rgb.R` | `terra` |  |
| D1 | `figD1_fusion_examples.R` | `terra` | As in the paper, the ESTARFM column of LST shows the Landsat LST, and the NDVI colour bar uses another ramp than the NDVI maps |
| S1 | `figS01_normalisation_bounds.R` | base R | Prints the numbers of values beyond the whiskers that the caption states |
| S2 | `figS02_monthly_rsmci_maps.R` | `terra` | 96 maps, laid out as Fig. 4 |
| S3 | `figS03_monthly_smadi_raw_maps.R` | `terra` | 96 maps, laid out as Fig. 4; values above 5 are drawn as 5 |
| S4 | `figS04_smadi_raw_spei_correlation_maps.R` | `terra`, `viridisLite` | As Fig. 5, also for the medians labelled WSZ |
| S5 | `figS05_lst_scatterplots.R` | base R | Removes the outliers and computes N, bias, ubRMSE and R from the daily values |
| S6 | `figS06_ndvi_scatterplots.R` | base R | As Fig. S5; "ESTRAFM" in the keys is the spelling of the paper for ESTARFM |
| S7 | `figS07_modis_viirs_ndvi_scatterplots.R` | base R | As Fig. S5 |
| S8 | `figS08_modis_viirs_annual_difference.R` | base R | Removes the outliers and computes the violins, the trends and the printed numbers from the daily values |
| S9 | `figS09_signed_spatial_correlation.R` | base R | The 31 weeks of Fig. 11; prints the number of values beyond the whiskers |
| S10 | `figS10_controlled_contrasts.R` | base R |  |
| S11 | `figS11_components.R` | base R |  |
| S12 | `figS12_moisture_regimes.R` | base R | Drawn from the archived bootstrap replicates; prints the share beyond the whiskers |
| S13 | `figS13_lead_lag.R` | base R | Medians and interquartile ranges computed from the site values |
| S14 | `figS14_relative_importance_australia_maps.R` | `terra`, `viridisLite` | Uses the map file of Fig. 14; the medians are rounded so that the three components add up to 1.00, as in the paper |
| S15 | `figS15_uncertainty.R` | base R |  |
| S16 | `figS16_decomposition.R` | base R |  |
| Tables S1–S7 | `tabS01_S07_supplement_tables.R` | base R | One CSV file per table, with the rounding of the paper |

Six files hold shared helpers and draw nothing by themselves:

| File | What it provides | Used by |
|---|---|---|
| `figure_utils.R` | Paths, palettes, map helpers and `save_png()` | All scripts |
| `australia_map_utils.R` | Panels and panel grids for maps of Australia | Figs. 4, 5, 14, S2, S3, S4, S14 |
| `tile_map_utils.R` | Page layout, zoom boxes, colour bars and braces for maps of single tiles | Figs. 6, 7, 9, 10, C1, D1 |
| `composite_utils.R` | Boxes, overlays, true-colour images and arrows for assembled figures | Figs. 1, 17, 18, A1, B1 |
| `scatterplot_utils.R` | Grids of 12 scatterplots with their metrics | Figs. S5, S6, S7 |
| `raincloud_utils.R` | Rain clouds, panel titles and keys | Figs. 11, S1, S9–S13, S15, S16 |

## How the figures compare with the paper

The scripts were rebuilt in December 2026 from the original plotting code and compared side by side with the figures of the paper.

- Every number printed in the figures equals the value in the paper, and so does every cell of Tables S1 to S7.
- Titles, keys, braces and labels that had been added in PowerPoint are drawn in R, within a few pixels of their places in the paper.
- The Australian coastline is the public-domain outline in `ancillary/`. It is smoother than the outline in the paper and lacks many small islands.
- Large maps are stored as the cells and colour classes that the figures show, so the colours agree while the files stay small. Use the [released dataset](https://doi.org/10.5281/zenodo.22622492) for new analyses.
- The notes in the first table name the features of the paper's figures that a reader would not expect from the captions. The scripts keep them.

## Source data

[`source_data/`](source_data/) holds the 105 files that the scripts read (40 MB). They were extracted from the processing store by [`scripts/analysis/step9.1_extract_figure_source_data.R`](../analysis/step9.1_extract_figure_source_data.R). [`source_data/README.md`](source_data/README.md) describes each file, its units and any rounding.
