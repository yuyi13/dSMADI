#!/usr/bin/env Rscript
# Script: figC1_cia_ndvi_vwi_rgb.R
# Objective: Reproduce Fig. C1: monthly Landsat NDVI, VWI and true colour in a 0.04-degree window of the Coleambally Irrigation Area, July 2019 to June 2020.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-03-26
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figC1_{ndvi,vwi,true_colour}_landsat.tif
# Outputs: scripts/figures/outputs/figC1_cia_ndvi_vwi_rgb.png
# Usage: Rscript scripts/figures/figC1_cia_ndvi_vwi_rgb.R
# Dependencies: R package terra
# Plotting adapted from the original analysis code: fig_a2_cia_ndvi_vwi_plot.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "tile_map_utils.R"))

# The map grid keeps the size of the original PNG (4800 x 1250 pixels) and its
# position on the slide; the margins hold the text and keys added for the paper.
PAGE <- describe_page(
  grid_width = 4800, grid_height = 1250,
  slide_left = 34.34, slide_top = 183.98, slide_width = 735.02,
  left = 122, right = 11, top = 367, bottom = 374
)
TEXT_SIZE      <- 13.36
KEY_LABEL_SIZE <- 15

# Limits of the colours; cells outside them are blank.
NDVI_ZLIM <- c(0, 1)
VWI_ZLIM  <- c(-0.6, 0.6)
COLOURS   <- spectral_ramp(64)

# Draw the true-colour composite of one month. The three layers hold display
# values from 0 to 255; cells without data stay blank. Each cell becomes an
# index into the list of its colours, so that image() can draw the composite in
# the same way as the other panels.
draw_true_colour <- function(layers) {
  values   <- terra::values(layers)
  has_data <- complete.cases(values)
  colours  <- rep(NA_character_, nrow(values))
  colours[has_data] <- rgb(values[has_data, 1], values[has_data, 2], values[has_data, 3], maxColorValue = 255)

  colour_list <- unique(colours[has_data])
  index_layer <- terra::rast(layers[[1]])
  terra::values(index_layer) <- match(colours, colour_list)
  draw_layer(index_layer, col = colour_list, breaks = seq(0.5, length(colour_list) + 0.5, by = 1))
}

# Draw the 3 x 12 panels, one column per month.
draw_maps <- function() {
  ndvi        <- terra::rast(source_data_path("figC1_ndvi_landsat.tif"))
  vwi         <- terra::rast(source_data_path("figC1_vwi_landsat.tif"))
  true_colour <- terra::rast(source_data_path("figC1_true_colour_landsat.tif"))

  par(mar = rep(0.2, 4), xaxs = "i", yaxs = "i")
  for (month_index in seq_len(terra::nlyr(ndvi))) {
    draw_layer(ndvi[[month_index]], zlim = NDVI_ZLIM, col = COLOURS)
    draw_layer(vwi[[month_index]], zlim = VWI_ZLIM, col = COLOURS)
    draw_true_colour(true_colour[[3 * (month_index - 1) + seq_len(3)]])
  }
}

# Row labels and one colour bar for NDVI and one for VWI.
draw_labels_and_keys <- function() {
  add_text(PAGE, 22.1, c(217.11, 277.23, 340.74), c("NDVI", "VWI", "RGB"), TEXT_SIZE, srt = 90)

  add_text(PAGE, 217.74, 390.95, "NDVI", TEXT_SIZE)
  add_colour_bar(
    PAGE, c(86.60, 338.60), c(403.91, 411.59), COLOURS, NDVI_ZLIM,
    ticks = seq(0, 1, by = 0.2), label_y = 425.8, size_pt = KEY_LABEL_SIZE, tick_length = 5.3, extend = FALSE
  )

  add_text(PAGE, 584.20, 390.95, "VWI", TEXT_SIZE)
  add_colour_bar(
    PAGE, c(459.20, 711.10), c(403.91, 411.59), COLOURS, VWI_ZLIM,
    ticks = seq(-0.6, 0.6, by = 0.2), label_y = 425.8, size_pt = KEY_LABEL_SIZE, tick_length = 5.3, extend = FALSE
  )
}

draw_figure <- function() {
  set_map_grid(PAGE, matrix(seq_len(36), nrow = 3))
  draw_maps()

  open_annotations(PAGE)
  add_month_titles(PAGE, TEXT_SIZE)
  draw_labels_and_keys()
}

save_png("figC1_cia_ndvi_vwi_rgb.png", width = PAGE$width, height = PAGE$height, draw = draw_figure)
