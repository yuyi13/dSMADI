#!/usr/bin/env Rscript
# Script: figS02_monthly_rsmci_maps.R
# Objective: Reproduce Fig. S2: monthly rSMCI maps of Australia from January 2016 to December 2023.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-26
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figS02_monthly_rsmci.tif; coastline in ancillary/
# Outputs: scripts/figures/outputs/figS02_monthly_rsmci_maps.png
# Usage: Rscript scripts/figures/figS02_monthly_rsmci_maps.R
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
    index_label = "rSMCI",
    label_x     = 1689,
    bar_x       = c(1886, 3310),
    zlim        = c(0, 1),
    ticks       = seq(0, 1, by = 0.2),
    tick_labels = sprintf("%.1f", seq(0, 1, by = 0.2))
  )
}

monthly_rsmci <- terra::rast(source_data_path("figS02_monthly_rsmci.tif"))

save_monthly_maps(
  "figS02_monthly_rsmci_maps.png",
  maps      = monthly_rsmci,
  zlim      = c(0, 1),
  draw_key  = draw_key,
  coastline = read_coastline()
)
