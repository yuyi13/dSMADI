#!/usr/bin/env Rscript
# Script: fig10_dsmadi_esi_spring_maps.R
# Objective: Reproduce Fig. 10: weekly dSMADI and ESI at Yanco in the springs of 2018, 2019, 2020 and 2023, with a 0.1-degree window around the Coleambally Irrigation Area enlarged.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-29
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig10_{dsmadi,esi}_yanco_{tile,zoom}.tif, fig10_panel_limits.csv
# Outputs: scripts/figures/outputs/fig10_dsmadi_esi_spring_maps.png
# Usage: Rscript scripts/figures/fig10_dsmadi_esi_spring_maps.R
# Dependencies: R package terra
# Plotting adapted from the original analysis code: fig_11_esi_compare.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "tile_map_utils.R"))

# The original PNG (1600 x 1650 pixels, 504 points wide on the slide) had outer
# margins of 8, 6, 0.5 and 0.5 text lines at the bottom, left, top and right.
# One line is 9.504 pixels at the text size of a 4 x 4 grid. The page adds 128
# pixels below for the two colour bars.
LINE_HEIGHT <- 9.504
SCALE       <- 1600 / 504
PAGE <- describe_page(
  grid_width  = 1600 - 6.5 * LINE_HEIGHT,
  grid_height = 1650 - 8.5 * LINE_HEIGHT,
  slide_left  = 17.74 + 6 * LINE_HEIGHT / SCALE,
  slide_top   = 27.62 + 0.5 * LINE_HEIGHT / SCALE,
  slide_width = (1600 - 6.5 * LINE_HEIGHT) / SCALE,
  left        = 6 * LINE_HEIGHT,
  right       = 0.5 * LINE_HEIGHT,
  top         = 0.5 * LINE_HEIGHT,
  bottom      = 8 * LINE_HEIGHT + 128
)
TEXT_SIZE      <- 14.5
PANEL_TEXT_CEX <- 3.5

# Yanco tile, the zoom window and the irrigated window of Fig. 7:
# c(xmin, xmax, ymin, ymax) in degrees.
TILE <- c(146, 147, -35.3, -34.3)
ZOOM <- c(146.05, 146.15, -34.75, -34.65)
CIA  <- c(146.07, 146.11, -34.74, -34.70)

# Dry conditions (high dSMADI, low ESI) are red.
INDICES <- list(
  dsmadi = list(label = "dSMADI", colours = rev(spectral_ramp(64))),
  esi    = list(label = "ESI", colours = spectral_ramp(64))
)

# Draw the four weekly maps of one row. The original code left the limits of
# the colours to image(), so the colours of each panel span the range of its
# own cells; the limits are read from the table that was saved with the maps.
# The colour bars, drawn for 0 to 1 as in the published figure, therefore hold
# approximately.
draw_map_row <- function(index_name, view_name, row_label, panel_limits, add_dates = FALSE) {
  layers <- terra::rast(source_data_path(paste0("fig10_", index_name, "_yanco_", view_name, ".tif")))
  weeks  <- as.Date(names(layers))

  for (week_index in seq_along(weeks)) {
    is_panel <- panel_limits$index == index_name & panel_limits$view == view_name & panel_limits$week == names(layers)[week_index]
    zlim     <- unlist(panel_limits[is_panel, c("minimum", "maximum")])
    draw_layer(layers[[week_index]], zlim = zlim, col = INDICES[[index_name]]$colours)

    # The irrigated window is a solid box on the tile and a dashed box on the
    # enlarged map.
    if (view_name == "tile") {
      draw_zoom_window(TILE, ZOOM)
      rect(CIA[1], CIA[3], CIA[2], CIA[4], lwd = 6)
    } else {
      rect(CIA[1], CIA[3], CIA[2], CIA[4], lwd = 6, lty = "dashed")
    }

    if (week_index == 1) {
      mtext(row_label, side = 2, line = 2, cex = PANEL_TEXT_CEX)
    }
    if (add_dates) {
      mtext(format(weeks[week_index], "%d %b %Y"), side = 1, line = 4.5, cex = PANEL_TEXT_CEX)
    }
  }
}

# One colour bar per index and the line between the two halves of the figure.
draw_keys <- function() {
  ticks <- seq(0, 1, by = 0.2)
  add_text(PAGE, 154.52, 553.07, INDICES$dsmadi$label, TEXT_SIZE)
  add_colour_bar(PAGE, c(52.68, 260.17), c(563.52, 571.23), INDICES$dsmadi$colours, c(0, 1), ticks, 581.6, TEXT_SIZE)

  add_text(PAGE, 398.80, 553.07, INDICES$esi$label, TEXT_SIZE)
  add_colour_bar(PAGE, c(295.73, 502.96), c(563.52, 571.23), INDICES$esi$colours, c(0, 1), ticks, 581.6, TEXT_SIZE)

  segments(35.94, 276.45, 519.25, 276.45, lwd = slide_lwd(PAGE, 2.25), lend = "butt")
}

draw_figure <- function() {
  panel_limits <- read.csv(source_data_path("fig10_panel_limits.csv"), stringsAsFactors = FALSE)

  set_map_grid(PAGE, matrix(seq_len(16), nrow = 4, byrow = TRUE))
  par(mar = rep(0.2, 4))
  draw_map_row("dsmadi", "tile", "dSMADI", panel_limits)
  draw_map_row("dsmadi", "zoom", "Zoomed", panel_limits)
  draw_map_row("esi", "tile", "ESI", panel_limits)
  draw_map_row("esi", "zoom", "Zoomed", panel_limits, add_dates = TRUE)

  open_annotations(PAGE)
  draw_keys()
}

save_png("fig10_dsmadi_esi_spring_maps.png", width = PAGE$width, height = PAGE$height, draw = draw_figure)
