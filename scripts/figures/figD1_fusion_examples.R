#!/usr/bin/env Rscript
# Script: figD1_fusion_examples.R
# Objective: Reproduce Fig. D1: observed and fused land surface temperature (LST) and NDVI at Whroo (WHR, 16 November 2018) and Yanco (YNC, 14 December 2019), with a 0.1-degree window of each tile enlarged.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-18
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figD1_{lst,ndvi}_{whroo_20181116,yanco_20191214}.tif and the same names ending in _zoom.tif
# Outputs: scripts/figures/outputs/figD1_fusion_examples.png
# Usage: Rscript scripts/figures/figD1_fusion_examples.R
# Dependencies: R package terra
# Plotting adapted from the original analysis code: fig_8_spatial_examples.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "tile_map_utils.R"))

# The map grid keeps the size of the original PNG (3200 x 1600 pixels) and its
# position on the slide; the margins hold the text and keys added for the paper.
PAGE <- describe_page(
  grid_width = 3200, grid_height = 1600,
  slide_left = 25.48, slide_top = 51.23, slide_width = 912.79,
  left = 66, right = 69, top = 62, bottom = 255
)
TEXT_SIZE  <- 16
LETTER_CEX <- 6

# Tile and zoom window of the two examples: c(xmin, xmax, ymin, ymax) in
# degrees.
EXAMPLES <- list(
  whroo_20181116 = list(tile = c(144.2, 145.2, -36.8, -35.8), zoom = c(144.98, 145.08, -36.72, -36.62)),
  yanco_20191214 = list(tile = c(146.0, 147.0, -35.3, -34.3), zoom = c(146.15, 146.25, -34.75, -34.65))
)

# Colours of the NDVI maps: the reversed ramp "haline" of the cmocean set, as
# provided by the R package pals (24 anchor colours that give the same 64
# colours). The published colour bar of NDVI was drawn with another ramp, the
# vegetation ramp of figure_utils.R, and is reproduced as published.
haline_ramp <- grDevices::colorRampPalette(c(
  "#2A186C", "#2E1B87", "#2B229F", "#1D35A1", "#11459A", "#0C5294", "#115D8F", "#19678C",
  "#22718A", "#2B7A89", "#328388", "#388D88", "#3E9886", "#44A284", "#4CAC80", "#55B67A",
  "#62BF72", "#73C869", "#8AD060", "#A4D75C", "#BEDC62", "#D5E171", "#EAE784", "#FDEF9A"
))

# The four columns of each variable: label and layer of the source data. The
# column labelled ESTARFM of LST shows the Landsat LST, as in the published
# figure; the processing store holds no ESTARFM product of LST.
VARIABLES <- list(
  lst  = list(
    zlim    = c(288, 328),
    colours = temperature_ramp(64),
    layers  = c("himawari", "landsat", "landsat", "ubestarfm"),
    labels  = c("Himawari", "Landsat", "ESTARFM", "ubESTARFM")
  ),
  ndvi = list(
    zlim    = c(0.1, 0.6),
    colours = rev(haline_ramp(64)),
    layers  = c("modis", "landsat", "estarfm", "ubestarfm"),
    labels  = c("MODIS", "Landsat", "ESTARFM", "ubESTARFM")
  )
)

# Letters of the 32 panels: a to z, then aa to af.
PANEL_LETTERS <- paste0("(", c(letters, paste0("a", letters[seq_len(6)])), ")")

# Draw one row of eight maps, LST and NDVI, for a tile or its zoom window. The
# source data hold the values clipped to the limits of the colours.
draw_map_row <- function(example_name, is_zoom, row_letters) {
  example      <- EXAMPLES[[example_name]]
  file_ending  <- ifelse(is_zoom, "_zoom.tif", ".tif")
  panel_number <- 0

  for (variable_name in names(VARIABLES)) {
    variable <- VARIABLES[[variable_name]]
    layers   <- terra::rast(source_data_path(paste0("figD1_", variable_name, "_", example_name, file_ending)))
    for (layer_name in variable$layers) {
      panel_number <- panel_number + 1
      draw_layer(layers[[layer_name]], zlim = variable$zlim, col = variable$colours)
      legend("topleft", legend = row_letters[panel_number], bty = "n", cex = LETTER_CEX)
      if (!is_zoom) {
        draw_zoom_window(example$tile, example$zoom)
      }
    }
  }
}

# Variables above, products below, sites on the left, dates on the right, and
# the lines that separate the variables and the sites.
draw_labels <- function() {
  column_x <- c(82.21, 196.65, 309.91, 424.35, 539.39, 653.84, 767.09, 881.53)
  labels   <- c(VARIABLES$lst$labels, VARIABLES$ndvi$labels)

  add_text(PAGE, c(251.70, 706.54), 40.95, c("LST", "NDVI"), TEXT_SIZE)
  add_text(PAGE, column_x, 521.4, labels, TEXT_SIZE)
  add_text(PAGE, 15.2, c(108.04, 221.58, 337.75, 449.70), c("WHR", "WHR zoomed", "YNC", "YNC zoomed"), TEXT_SIZE, srt = 90)
  add_text(PAGE, 950.39, c(166.30, 399.68), c("16 Nov 2018", "14 Dec 2019"), TEXT_SIZE, srt = 90)

  line_lwd <- slide_lwd(PAGE, 2.25)
  segments(26.49, 279.34, 937.26, 279.34, lwd = line_lwd, lend = "butt")
  segments(481.87, 52.86, 481.87, 506.40, lwd = line_lwd, lend = "butt")
}

# Colour bars of LST and NDVI.
draw_keys <- function() {
  add_text(PAGE, 101.63, 556.20, "LST (K)", TEXT_SIZE)
  add_colour_bar(
    PAGE, c(153.81, 409.14), c(547.13, 556.77),
    VARIABLES$lst$colours, VARIABLES$lst$zlim,
    ticks = seq(290, 320, by = 10), label_y = 571.5, size_pt = TEXT_SIZE, tick_length = 3.4, digits = 0
  )

  add_text(PAGE, 565.98, 556.20, "NDVI", TEXT_SIZE)
  add_colour_bar(
    PAGE, c(612.69, 867.86), c(547.13, 556.77),
    vegetation_ramp(64), VARIABLES$ndvi$zlim,
    ticks = seq(0.1, 0.6, by = 0.1), label_y = 571.5, size_pt = TEXT_SIZE, tick_length = 3.4
  )
}

draw_figure <- function() {
  set_map_grid(PAGE, matrix(seq_len(32), nrow = 4, byrow = TRUE))
  par(mar = rep(0.5, 4))
  draw_map_row("whroo_20181116", is_zoom = FALSE, PANEL_LETTERS[seq_len(8)])
  draw_map_row("whroo_20181116", is_zoom = TRUE, PANEL_LETTERS[8 + seq_len(8)])
  draw_map_row("yanco_20191214", is_zoom = FALSE, PANEL_LETTERS[16 + seq_len(8)])
  draw_map_row("yanco_20191214", is_zoom = TRUE, PANEL_LETTERS[24 + seq_len(8)])

  open_annotations(PAGE)
  draw_labels()
  draw_keys()
}

save_png("figD1_fusion_examples.png", width = PAGE$width, height = PAGE$height, draw = draw_figure)
