#!/usr/bin/env Rscript
# Script: composite_utils.R
# Objective: Provide the pixel boxes, overlays, true-colour images and arrows shared by the figures that were assembled from several pictures (Figs. 1, 17, 18, A1 and B1).
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: None; the figure scripts pass their own source data.
# Outputs: Helper functions only; the figures are written by the calling scripts.
# Usage: source(file.path(get_script_dir(), "composite_utils.R")) after figure_utils.R
# Dependencies: figure_utils.R; R package terra for level_colours()

# ----------------------------------------------------------------------------
# Placement
# ----------------------------------------------------------------------------

# Place the plot region of the next plot in a box of the figure: left, right,
# top and bottom edge in pixels from the top-left corner. page holds the width
# and height of the figure in pixels. The whole figure is the margin of the
# plot, so axes, titles and labels can fall outside the box. cex is the text
# scale that the picture had inside the published figure.
open_box <- function(box, page, cex = 1) {
  par(cex = cex)
  par(
    fig = c(0, 1, 0, 1),
    plt = c(box[1:2] / page[1], 1 - box[4:3] / page[2]),
    new = TRUE
  )
}

# Open pixel coordinates over the whole figure, for the labels, keys and
# arrows that lie on top of the finished panels.
open_overlay <- function(page) {
  par(oma = c(0, 0, 0, 0))
  par(cex = 1, fig = c(0, 1, 0, 1), new = TRUE)
  open_strip(page[1], page[2])
}

# ----------------------------------------------------------------------------
# Images and arrows
# ----------------------------------------------------------------------------

# Colours of a true-colour image whose three layers hold the display levels 0
# to 255, as a matrix for rasterImage().
level_colours <- function(layers) {
  levels <- terra::values(layers)
  matrix(
    grDevices::rgb(levels[, 1], levels[, 2], levels[, 3], maxColorValue = 255),
    nrow  = nrow(layers),
    byrow = TRUE
  )
}

# Straight arrow in pixel coordinates with a filled head that ends at the
# point (x_to, y_to). head is the length and the width of the head.
draw_arrow <- function(x_from, y_from, x_to, y_to, colour, lwd, head) {
  shaft  <- c(x_to - x_from, y_to - y_from)
  along  <- shaft / sqrt(sum(shaft^2))
  across <- c(-along[2], along[1])
  base   <- c(x_to, y_to) - along * head

  segments(x_from, y_from, base[1], base[2], col = colour, lwd = lwd, lend = "butt")
  polygon(
    c(x_to, base[1] + across[1] * head / 2, base[1] - across[1] * head / 2),
    c(y_to, base[2] + across[2] * head / 2, base[2] - across[2] * head / 2),
    col    = colour,
    border = NA
  )
}

# North arrow in pixel coordinates, given by its top-left corner and height.
# The letter takes a fifth of the height.
draw_north_arrow <- function(left, top, height) {
  x <- function(share) left + share * height * 0.387
  y <- function(share) top + share * height

  text(x(0.5), y(0.097), labels = "N", family = "serif", cex = 0.194 * height / abs(strheight("N", family = "serif")))
  polygon(x(c(0.5, 0.01, 0.5)), y(c(0.22, 0.99, 0.79)), col = "white", border = "black", lwd = height / 60)
  polygon(x(c(0.5, 1, 0.5)), y(c(0.215, 1, 0.79)), col = "black", border = NA)
}
