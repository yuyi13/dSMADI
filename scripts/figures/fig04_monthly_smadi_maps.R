#!/usr/bin/env Rscript
# Script: fig04_monthly_smadi_maps.R
# Objective: Reproduce Fig. 4: monthly SMADI maps of Australia from January 2016 to December 2023, with the outline of the wheat-sheep zone.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-29
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig04_monthly_smadi.tif; outlines in ancillary/
# Outputs: scripts/figures/outputs/fig04_monthly_smadi_maps.png
# Usage: Rscript scripts/figures/fig04_monthly_smadi_maps.R
# Dependencies: R package terra
# Plotting adapted from the original analysis code: fig_4_aus_pattern.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "australia_map_utils.R"))

# Key below the maps, at the positions of the published figure: the colour bar
# on the left and the symbol of the wheat-sheep zone on the right.
draw_key <- function() {
  draw_monthly_colour_bar(
    index_label = "SMADI",
    label_x     = 625,
    bar_x       = c(832, 2255),
    zlim        = c(0, 1),
    ticks       = seq(0, 1, by = 0.2),
    tick_labels = sprintf("%.1f", seq(0, 1, by = 0.2))
  )
  text(3905, 95, labels = "Wheat-sheep zone (WSZ)", col = "red", cex = MONTHLY_TEXT_CEX)
  rect(4552, 47, 4704, 144, border = "red", lwd = 18)
}

monthly_smadi <- terra::rast(source_data_path("fig04_monthly_smadi.tif"))

save_monthly_maps(
  "fig04_monthly_smadi_maps.png",
  maps      = monthly_smadi,
  zlim      = c(0, 1),
  draw_key  = draw_key,
  coastline = read_australian_coastline(),
  zone      = read_wheat_sheep_zone()
)
