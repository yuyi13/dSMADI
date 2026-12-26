#!/usr/bin/env Rscript
# Script: figS03_monthly_smadi_raw_maps.R
# Objective: Reproduce Fig. S3: monthly maps of SMADI before the logarithmic transformation from January 2016 to December 2023 (values above 5 drawn as 5).
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-26
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS03_monthly_smadi_raw.tif; coastline in ancillary/
# Outputs: scripts/figures/outputs/figS03_monthly_smadi_raw_maps.png
# Usage: Rscript scripts/figures/figS03_monthly_smadi_raw_maps.R
# Dependencies: R package terra
# Plotting adapted from the original analysis code: fig_9_multi_ci.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "australia_map_utils.R"))

# Colour bar centred below the maps, at the position of the published figure.
draw_key <- function() {
  draw_monthly_colour_bar(
    index_label = expression(SMADI[raw]),
    label_x     = 1625,
    bar_x       = c(1885, 3308),
    zlim        = c(0, 5),
    ticks       = 0:5,
    tick_labels = 0:5
  )
}

monthly_smadi_raw <- terra::rast(source_data_path("figS03_monthly_smadi_raw.tif"))

save_monthly_maps(
  "figS03_monthly_smadi_raw_maps.png",
  maps      = monthly_smadi_raw,
  zlim      = c(0, 5),
  draw_key  = draw_key,
  coastline = read_coastline()
)
