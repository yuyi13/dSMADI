#!/usr/bin/env Rscript
# Script: figS05_lst_scatterplots.R
# Objective: Reproduce Fig. S5 of the dSMADI paper: scatterplots of daily Himawari LST and 100 m ubESTARFM LST against in situ LST at the 12 OzFlux towers from January 2016 to August 2022, with bias, unbiased RMSE and correlation (R).
# Author: Yi Yu (with assistance from Claude)
# Created: 2024-09-18
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS05_daily_lst.csv
# Outputs: scripts/figures/outputs/figS05_lst_scatterplots.png
# Usage: Rscript scripts/figures/figS05_lst_scatterplots.R
# Dependencies: base R; scatterplot_utils.R
# Plotting adapted from the original analysis code: fig_s4+s5_scatterplots.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "scatterplot_utils.R"))

# Days on which either product differs from the tower by more than this value
# (K) were treated as outliers in the paper, for example undetected clouds.
MAX_DIFFERENCE <- 10

daily  <- utils::read.csv(source_data_path("figS05_daily_lst.csv"), stringsAsFactors = FALSE)
usable <- abs(daily$lst_himawari - daily$lst_in_situ) <= MAX_DIFFERENCE &
  abs(daily$lst_ubestarfm - daily$lst_in_situ) <= MAX_DIFFERENCE
daily  <- daily[usable, ]

draw_panel <- function(site, panel_letter) {
  pairs <- daily[daily$site == site, ]
  draw_two_product_panel(
    reference     = pairs$lst_in_situ,
    first         = pairs$lst_himawari,
    second        = pairs$lst_ubestarfm,
    product_names = c("Himawari", "ubESTARFM"),
    limits        = c(265, 330),
    panel_letter  = panel_letter,
    site          = site,
    label_at      = c(260, 333),
    key_at        = c(266, 324)
  )
}

save_scatter_grid(
  "figS05_lst_scatterplots.png",
  x_title    = expression(paste(italic("In-situ"), " LST (K)")),
  y_title    = "Himawari & fused LST (K)",
  draw_panel = draw_panel
)
