#!/usr/bin/env Rscript
# Script: figS06_ndvi_scatterplots.R
# Objective: Reproduce Fig. S6 of the dSMADI paper: scatterplots of daily 100 m ESTARFM and ubESTARFM NDVI against MCD43A4 NDVI at the 12 OzFlux towers in 2016-2023, with bias, unbiased RMSE and correlation (R).
# Author: Yi Yu (with assistance from Claude)
# Created: 2024-09-18
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS06_daily_ndvi.csv
# Outputs: scripts/figures/outputs/figS06_ndvi_scatterplots.png
# Usage: Rscript scripts/figures/figS06_ndvi_scatterplots.R
# Dependencies: base R; scatterplot_utils.R
# Plotting adapted from the original analysis code: fig_s4+s5_scatterplots.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "scatterplot_utils.R"))

# Days on which either fused NDVI differs from MCD43A4 by more than this value
# were treated as outliers in the paper.
MAX_DIFFERENCE <- 0.2

daily  <- utils::read.csv(source_data_path("figS06_daily_ndvi.csv"), stringsAsFactors = FALSE)
usable <- abs(daily$ndvi_estarfm - daily$ndvi_mcd43a4) <= MAX_DIFFERENCE &
  abs(daily$ndvi_ubestarfm - daily$ndvi_mcd43a4) <= MAX_DIFFERENCE
daily  <- daily[usable, ]

# The published figure prints the name ESTARFM as "ESTRAFM"; the spelling is
# kept so that this figure is identical to the published one.
draw_panel <- function(site, panel_letter) {
  pairs <- daily[daily$site == site, ]
  draw_two_product_panel(
    reference     = pairs$ndvi_mcd43a4,
    first         = pairs$ndvi_estarfm,
    second        = pairs$ndvi_ubestarfm,
    product_names = c("ESTRAFM", "ubESTARFM"),
    limits        = c(0, 1),
    panel_letter  = panel_letter,
    site          = site,
    label_at      = c(-0.08, 1.05),
    key_at        = c(0.01, 0.915)
  )
}

save_scatter_grid(
  "figS06_ndvi_scatterplots.png",
  x_title    = "MCD43A4 NDVI (nadir-adjusted)",
  y_title    = "Fused NDVI",
  draw_panel = draw_panel
)
