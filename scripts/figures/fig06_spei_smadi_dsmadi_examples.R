#!/usr/bin/env Rscript
# Script: fig06_spei_smadi_dsmadi_examples.R
# Objective: Reproduce Fig. 6: SPEI-12, SMADI (5 km) and dSMADI (100 m) at Ridgefield (RIG), Whroo (WHR) and Yanco (YNC) in spring 2019, with a 0.1-degree cropland window of each tile enlarged.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-26
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig06_{spei12,smadi_5km,dsmadi_100m}_{ridgefield,whroo,yanco}.tif and fig06_dsmadi_100m_{ridgefield,whroo,yanco}_zoom.tif
# Outputs: scripts/figures/outputs/fig06_spei_smadi_dsmadi_examples.png
# Usage: Rscript scripts/figures/fig06_spei_smadi_dsmadi_examples.R
# Dependencies: R package terra
# Plotting adapted from the original analysis code: fig_9_multi_ci.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "tile_map_utils.R"))

# The map grid keeps the size of the original PNG (2700 x 1800 pixels) and its
# position on the slide; the margins hold the text and keys added for the paper.
PAGE <- describe_page(
  grid_width = 2700, grid_height = 1800,
  slide_left = 26.09, slide_top = 51.84, slide_width = 795.37,
  left = 69, right = 63, top = 65, bottom = 197
)
TEXT_SIZE <- 14

# Tile and zoom window of each site: c(xmin, xmax, ymin, ymax) in degrees.
SITES <- list(
  ridgefield = list(code = "RIG", tile = c(116.5, 117.5, -32.6, -31.6), zoom = c(116.95, 117.05, -32.50, -32.40)),
  whroo      = list(code = "WHR", tile = c(144.2, 145.2, -36.8, -35.8), zoom = c(144.60, 144.70, -36.50, -36.40)),
  yanco      = list(code = "YNC", tile = c(146.0, 147.0, -35.3, -34.3), zoom = c(146.05, 146.15, -34.75, -34.65))
)

# The three indices, one pair of rows each. Dry conditions are red: low values
# of SPEI-12 and high values of SMADI and dSMADI.
INDICES <- list(
  spei12      = list(label = "SPEI-12", zlim = c(-2, 0), colours = spectral_ramp(64)),
  smadi_5km   = list(label = "SMADI", zlim = c(0, 1), colours = rev(spectral_ramp(64))),
  dsmadi_100m = list(label = "dSMADI", zlim = c(0, 1), colours = rev(spectral_ramp(64)))
)

# Month labels of the published figure. The SPEI-12 maps are those of August,
# September and October 2019 (see the layer names of the source data), one
# month earlier than their labels; the SMADI and dSMADI maps agree with them.
MONTH_LABELS <- c("Sep 2019", "Oct 2019", "Nov 2019")

# Read the zoomed maps of one index: 100 m maps have their own file, the few
# cells of the coarse maps are cut from the tile.
read_zoom_layers <- function(index_name, site_name, tile_layers) {
  if (index_name == "dsmadi_100m") {
    return(terra::rast(source_data_path(paste0("fig06_", index_name, "_", site_name, "_zoom.tif"))))
  }
  terra::crop(tile_layers, terra::ext(SITES[[site_name]]$zoom))
}

# Draw the three months of one index at one site, the tile above its zoom
# window.
draw_site_maps <- function(index_name, site_name) {
  index       <- INDICES[[index_name]]
  site        <- SITES[[site_name]]
  tile_layers <- terra::rast(source_data_path(paste0("fig06_", index_name, "_", site_name, ".tif")))
  zoom_layers <- read_zoom_layers(index_name, site_name, tile_layers)

  for (month_index in seq_along(MONTH_LABELS)) {
    draw_layer(tile_layers[[month_index]], zlim = index$zlim, col = index$colours)
    draw_zoom_window(site$tile, site$zoom)
    draw_layer(zoom_layers[[month_index]], zlim = index$zlim, col = index$colours)
  }
}

# Site codes above, months below, indices on the left, map extents on the
# right, and the lines that separate sites and indices.
draw_labels <- function() {
  column_x <- 26.09 + 795.37 * (seq_len(9) - 0.5) / 9
  row_y    <- 51.84 + 530.25 * (seq_len(6) - 0.5) / 6
  index_y  <- c(138.92, 316.96, 496.40)

  add_text(PAGE, column_x[c(2, 5, 8)], 39.8, vapply(SITES, function(site) site$code, character(1)), TEXT_SIZE)
  add_text(PAGE, column_x, 595, rep(MONTH_LABELS, times = 3), TEXT_SIZE)
  add_text(PAGE, 13.99, index_y, vapply(INDICES, function(index) index$label, character(1)), TEXT_SIZE, srt = 90)
  add_text(PAGE, 833.60, row_y, rep(c("Local", "Zoomed"), times = 3), TEXT_SIZE, srt = 90)

  line_lwd <- slide_lwd(PAGE, 2.25)
  segments(c(291.38, 556.19), 51.84, c(291.38, 556.19), 582.09, lwd = line_lwd, lend = "butt")
  segments(26.09, c(228.85, 405.45), 821.46, c(228.85, 405.45), lwd = line_lwd, lend = "butt")
}

# One colour bar for SPEI-12 and one for both forms of SMADI.
draw_keys <- function() {
  add_text(PAGE, 91.20, 618.84, "SPEI", TEXT_SIZE)
  add_colour_bar(
    PAGE, c(119.98, 327.05), c(613.76, 621.48),
    INDICES$spei12$colours, INDICES$spei12$zlim,
    ticks = seq(-2, 0, by = 0.4), label_y = 633.0, size_pt = TEXT_SIZE
  )

  add_text(PAGE, 514.04, 618.84, "(d)SMADI", TEXT_SIZE)
  add_colour_bar(
    PAGE, c(554.75, 762.04), c(614.25, 621.96),
    INDICES$smadi_5km$colours, INDICES$smadi_5km$zlim,
    ticks = seq(0, 1, by = 0.2), label_y = 633.0, size_pt = TEXT_SIZE
  )
}

draw_figure <- function() {
  # Each index takes 18 panels in two rows, filled column by column, so that
  # every zoomed map stands below its tile.
  set_map_grid(PAGE, rbind(
    matrix(seq_len(18), nrow = 2),
    matrix(18 + seq_len(18), nrow = 2),
    matrix(36 + seq_len(18), nrow = 2)
  ))
  par(mar = rep(0.2, 4))

  for (index_name in names(INDICES)) {
    for (site_name in names(SITES)) {
      draw_site_maps(index_name, site_name)
    }
  }

  open_annotations(PAGE)
  draw_labels()
  draw_keys()
}

save_png("fig06_spei_smadi_dsmadi_examples.png", width = PAGE$width, height = PAGE$height, draw = draw_figure)
