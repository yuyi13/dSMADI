#!/usr/bin/env Rscript
# Script: figS07_modis_viirs_ndvi_scatterplots.R
# Objective: Reproduce Fig. S7 of the dSMADI paper: scatterplots of daily MCD43A4 (MODIS) NDVI against VNP43IA4 (VIIRS) NDVI at the 12 OzFlux towers in 2016-2023, with bias, unbiased RMSE and correlation (R).
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-07-06
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS07_daily_modis_viirs_ndvi.csv
# Outputs: scripts/figures/outputs/figS07_modis_viirs_ndvi_scatterplots.png
# Usage: Rscript scripts/figures/figS07_modis_viirs_ndvi_scatterplots.R
# Dependencies: base R; scatterplot_utils.R
# Plotting adapted from the original analysis code: fig_s6_modis_viirs_scatterplot.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "scatterplot_utils.R"))

# A day is an outlier when its difference between the two products departs from
# the median difference of the site by more than this number of scaled median
# absolute deviations.
MAX_DEVIATIONS <- 3

daily <- utils::read.csv(source_data_path("figS07_daily_modis_viirs_ndvi.csv"), stringsAsFactors = FALSE)

# Pairs of one site without the outliers.
select_pairs <- function(site) {
  pairs      <- daily[daily$site == site, ]
  difference <- pairs$ndvi_mcd43a4 - pairs$ndvi_vnp43ia4
  deviation  <- abs(difference - stats::median(difference))
  pairs[deviation <= MAX_DEVIATIONS * stats::mad(difference), ]
}

draw_panel <- function(site, panel_letter) {
  pairs     <- select_pairs(site)
  agreement <- compute_agreement(pairs$ndvi_mcd43a4, pairs$ndvi_vnp43ia4)

  open_scatter_panel(c(0, 1))
  points(pairs$ndvi_vnp43ia4, pairs$ndvi_mcd43a4, pch = 21, bg = SECOND_COLOUR, col = EDGE_COLOUR, cex = 2)
  draw_reference_line_and_label(panel_letter, site, nrow(pairs), label_at = c(-0.08, 1.05))
  legend(
    "bottomright",
    legend = sprintf(c("Bias = %.2f", "ubRMSE = %.2f", "R = %.2f"), unlist(agreement)),
    bty    = "n",
    cex    = PANEL_TEXT_CEX
  )
}

save_scatter_grid(
  "figS07_modis_viirs_ndvi_scatterplots.png",
  x_title    = "VNP43IA4 NDVI",
  y_title    = "MCD43A4 NDVI",
  draw_panel = draw_panel
)
