#!/usr/bin/env Rscript
# Script: fig09_bivariate_climatology_maps.R
# Objective: Reproduce Fig. 9: maps of the joint classes of the long-term median ESI and dSMADI at Ridgefield (RIG), Whroo (WHR) and Yanco (YNC), with the bivariate legend.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-28
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig09_bivariate_class_{ridgefield,whroo,yanco}.tif
# Outputs: scripts/figures/outputs/fig09_bivariate_climatology_maps.png
# Usage: Rscript scripts/figures/fig09_bivariate_climatology_maps.R
# Dependencies: R package terra
# Plotting adapted from the original analysis code: fig_13_spatial_var_v3.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "tile_map_utils.R"))

# The map row keeps the size of the original PNG (1500 x 550 pixels) and its
# position on the slide; the margins hold the titles and the legend added for
# the paper.
PAGE <- describe_page(
  grid_width = 1500, grid_height = 550,
  slide_left = 0, slide_top = 45.08, slide_width = 760.32,
  left = 4, right = 388, top = 24, bottom = 4
)
TEXT_SIZE        <- 16
LEGEND_TEXT_SIZE <- 15.4

SITES <- c(ridgefield = "(a) RIG", whroo = "(b) WHR", yanco = "(c) YNC")

# Three classes of equal cell counts per index. A map cell holds
# (dSMADI class - 1) * 3 + ESI class.
N_CLASSES <- 3

# Colours of high ESI and high dSMADI: NEJM blue and red with an opacity of
# 80%, as in the original code; low values of both are white.
ESI_COLOUR    <- adjustcolor(NEJM_COLOURS[["blue"]], alpha.f = 0.8)
DSMADI_COLOUR <- adjustcolor(NEJM_COLOURS[["red"]], alpha.f = 0.8)
LOW_COLOUR    <- "#FFFFFF"

# Mix two colours, including their opacity, with the given weight of the
# second colour.
mix_colours <- function(first, second, second_weight) {
  mixed <- (1 - second_weight) * col2rgb(first, alpha = TRUE) + second_weight * col2rgb(second, alpha = TRUE)
  rgb(mixed[1], mixed[2], mixed[3], mixed[4], maxColorValue = 255)
}

# Matrix of the class colours, with one row per dSMADI class and one column per
# ESI class. The four corners are white, blue (ESI), red (dSMADI) and the equal
# mixture of blue and red; the other colours are interpolated between them.
build_bivariate_palette <- function(n_classes) {
  as_rgba  <- function(colour) col2rgb(colour, alpha = TRUE) / 255
  low_low  <- as_rgba(LOW_COLOUR)
  high_esi <- as_rgba(ESI_COLOUR)
  high_dry <- as_rgba(DSMADI_COLOUR)
  high_all <- as_rgba(mix_colours(ESI_COLOUR, DSMADI_COLOUR, 0.5))
  weights  <- (seq_len(n_classes) - 1) / (n_classes - 1)

  palette <- matrix(NA_character_, nrow = n_classes, ncol = n_classes)
  for (dsmadi_class in seq_len(n_classes)) {
    for (esi_class in seq_len(n_classes)) {
      dry_weight <- weights[dsmadi_class]
      esi_weight <- weights[esi_class]
      rgba <- (1 - esi_weight) * (1 - dry_weight) * low_low +
        esi_weight * (1 - dry_weight) * high_esi +
        (1 - esi_weight) * dry_weight * high_dry +
        esi_weight * dry_weight * high_all
      palette[dsmadi_class, esi_class] <- rgb(rgba[1], rgba[2], rgba[3], alpha = rgba[4])
    }
  }
  palette
}

# Draw the class map of one site with all 1000 x 1000 cells, as the original
# code did, and a frame.
draw_class_map <- function(site_name, palette) {
  classes <- terra::rast(source_data_path(paste0("fig09_bivariate_class_", site_name, ".tif")))
  draw_all_cells(classes, col = as.vector(t(palette)), breaks = seq(0.5, N_CLASSES^2 + 0.5, by = 1))
  box()
}

# Legend: the nine class colours with ESI rising to the right and dSMADI
# upwards.
draw_bivariate_legend <- function(palette) {
  square_x <- c(826.4, 956.4)
  square_y <- c(246.6, 116.5)
  arrow_x  <- 809.5
  arrow_y  <- 263.4

  # The first row of a raster image is its top row: high dSMADI.
  rasterImage(
    as.raster(palette[rev(seq_len(N_CLASSES)), ]),
    square_x[1], square_y[1], square_x[2], square_y[2],
    interpolate = FALSE
  )
  rect(square_x[1], square_y[1], square_x[2], square_y[2], border = "grey30", lwd = slide_lwd(PAGE, 0.5))

  arrow_lwd <- slide_lwd(PAGE, 0.8)
  arrows(square_x[1], arrow_y, square_x[2], arrow_y, length = 0.09, lwd = arrow_lwd)
  arrows(arrow_x, square_y[1], arrow_x, square_y[2], length = 0.09, lwd = arrow_lwd)

  add_text(PAGE, square_x[1], 281.2, "Low", LEGEND_TEXT_SIZE, adj = c(0, 0.5))
  add_text(PAGE, square_x[2], 281.2, "High", LEGEND_TEXT_SIZE, adj = c(1, 0.5))
  add_text(PAGE, 794.9, square_y[1], "Low", LEGEND_TEXT_SIZE, srt = 90, adj = c(0, 0.5))
  add_text(PAGE, 794.9, square_y[2], "High", LEGEND_TEXT_SIZE, srt = 90, adj = c(1, 0.5))

  add_text(PAGE, 890.75, 96.55, "Bivariate legend", TEXT_SIZE)
  add_text(PAGE, 893.69, 304.29, "ESI", TEXT_SIZE)
  add_text(PAGE, 773.65, 188.21, "dSMADI", TEXT_SIZE, srt = 90)
}

draw_figure <- function() {
  palette <- build_bivariate_palette(N_CLASSES)

  set_map_grid(PAGE, matrix(seq_along(SITES), nrow = 1))
  par(mar = c(0.2, 0.2, 2.25, 0.2))
  for (site_name in names(SITES)) {
    draw_class_map(site_name, palette)
  }

  open_annotations(PAGE)
  add_text(PAGE, c(124.68, 380.16, 635.64), 40.95, SITES, TEXT_SIZE)
  draw_bivariate_legend(palette)
}

save_png("fig09_bivariate_climatology_maps.png", width = PAGE$width, height = PAGE$height, draw = draw_figure)
