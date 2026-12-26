#!/usr/bin/env Rscript
# Script: fig03_log_transformation.R
# Objective: Reproduce Fig. 3: the logarithmic transformation of SMADI_raw (0 to 40) into SMADI (0 to 1), with a zoomed window and the ranges dominated by water and energy or by vegetation.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-01-07
# Last updated: 2026-12-22
# Inputs: None; the figure is drawn from the formula of the transformation.
# Outputs: scripts/figures/outputs/fig03_log_transformation.png
# Usage: Rscript scripts/figures/fig03_log_transformation.R
# Dependencies: base R
# Plotting adapted from the original analysis code: fig_3_log_illu.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))

# Canvas in units of one pixel of the published figure. All positions below are
# canvas units from the top-left corner. The figure is written with two pixels
# per unit.
CANVAS_WIDTH    <- 1929
CANVAS_HEIGHT   <- 1342
PIXELS_PER_UNIT <- 2

# Frames of the main plot and of the zoomed window (left, right, top, bottom),
# and the white area that separates the zoomed window from the main plot.
MAIN_FRAME      <- c(155.5, 1728.7, 194, 1224)
ZOOM_FRAME      <- c(1008.5, 1620.5, 473.3, 968)
ZOOM_BACKGROUND <- c(926.5, 1620.5, 474, 1024)

# Text of 20 points on the slide is 41.7 units high; it is the base text size
# (cex = 1). The other sizes are relative to it: axis labels and the numbers
# next to the points.
BASE_TEXT_SIZE <- 41.7
AXIS_CEX       <- 0.963
NUMBER_CEX     <- 1.48

# Colours of the ranges and of the annotations added in PowerPoint.
BAND_COLOUR       <- adjustcolor("lightblue", alpha.f = 0.25)
ANNOTATION_COLOUR <- "#4472C4"
TITLE_BOX_COLOUR  <- "#DEEAF6"

# Upper limit of the range dominated by water and energy.
RANGE_LIMIT <- 5

# Line width of a line that is `units` canvas units wide; a line width of one
# is 1/96 inch, which is 0.75 units at 72 units per inch.
line_width <- function(units) {
  units / 0.75
}

# The transformation of the paper: logarithm to the base 40 of SMADI_raw + 1.
transform_smadi <- function(smadi_raw) {
  log(smadi_raw + 1, base = 40)
}

# Open a plot region at a frame of the canvas.
open_frame <- function(frame, xlim, ylim) {
  par(
    plt = c(frame[1:2] / CANVAS_WIDTH, 1 - frame[4:3] / CANVAS_HEIGHT),
    new = TRUE
  )
  plot.new()
  plot.window(xlim = xlim, ylim = ylim, xaxs = "i", yaxs = "i")
}

# Draw the left and bottom axes with outward ticks.
draw_axes <- function(ticks_x, ticks_y, labels_y) {
  box(bty = "l", lwd = line_width(2.9))
  axis(
    1,
    at = ticks_x, lwd = 0, lwd.ticks = line_width(2.9), tcl = -0.15,
    mgp = c(3, 0.24, 0), cex.axis = AXIS_CEX
  )
  axis(
    2,
    at = ticks_y, labels = labels_y, lwd = 0, lwd.ticks = line_width(2.9), tcl = -0.15,
    mgp = c(3, 0.45, 0), cex.axis = AXIS_CEX, las = 1
  )
}

# Main plot: the curve over the whole range, with guides, points and numbers
# for SMADI_raw = 1 to 5 inside the light blue band.
draw_main_plot <- function() {
  thresholds   <- seq_len(RANGE_LIMIT)
  is_limit     <- thresholds == RANGE_LIMIT
  guide_width  <- line_width(ifelse(is_limit, 2.9, 2.3))
  guide_colour <- c(adjustcolor("black", alpha.f = 0.6), adjustcolor("black", alpha.f = 0.7))[is_limit + 1]

  open_frame(MAIN_FRAME, xlim = c(0, 40.8), ylim = c(0, 1.03))
  abline(v = seq(0, 40, by = 10), h = seq(0, 1, by = 0.25), col = "grey92", lwd = line_width(2.9))
  rect(0, 0, RANGE_LIMIT, 1, col = BAND_COLOUR, border = NA)

  smadi_raw <- seq(0, 40, length.out = 1200)
  lines(smadi_raw, transform_smadi(smadi_raw), lwd = line_width(6.3))

  segments(
    0, transform_smadi(thresholds), RANGE_LIMIT, transform_smadi(thresholds),
    lty = "dashed", lwd = guide_width, col = guide_colour
  )
  segments(thresholds, 0, thresholds, 1, lty = "dashed", lwd = guide_width, col = guide_colour)
  points(thresholds, transform_smadi(thresholds), pch = 16, cex = 0.82)
  text(thresholds + 0.35, transform_smadi(thresholds) - 0.05, labels = thresholds, cex = NUMBER_CEX)

  draw_axes(seq(0, 40, by = 10), seq(0, 1, by = 0.25), sprintf("%.2f", seq(0, 1, by = 0.25)))
}

# Zoomed window: the curve for SMADI_raw from 0 to 5 on a white background.
draw_zoomed_window <- function() {
  par(new = TRUE)
  open_strip(CANVAS_WIDTH, CANVAS_HEIGHT)
  rect(ZOOM_BACKGROUND[1], ZOOM_BACKGROUND[4], ZOOM_BACKGROUND[2], ZOOM_BACKGROUND[3], col = "white", border = NA)

  open_frame(ZOOM_FRAME, xlim = c(0, 5.15), ylim = c(0, 1.05 * transform_smadi(RANGE_LIMIT)))
  abline(v = seq(0, 5), h = seq(0, 0.5, by = 0.1), col = "grey75", lty = "dashed", lwd = line_width(1.7))
  rect(0, 0, RANGE_LIMIT, 1, col = BAND_COLOUR, border = NA)

  smadi_raw <- seq(0, RANGE_LIMIT, length.out = 400)
  lines(smadi_raw, transform_smadi(smadi_raw), lwd = line_width(6.3))

  box(lwd = line_width(1.8))
  draw_axes(seq(0, 5), seq(0, 0.5, by = 0.1), sprintf("%.1f", seq(0, 0.5, by = 0.1)))
}

# Draw a rectangle with rounded corners around a centre.
draw_rounded_box <- function(centre_x, centre_y, width, height, radius) {
  angle  <- seq(0, pi / 2, length.out = 20)
  corner <- rbind(
    cbind(width / 2 - radius + radius * cos(angle), height / 2 - radius + radius * sin(angle)),
    cbind(-width / 2 + radius - radius * sin(angle), height / 2 - radius + radius * cos(angle))
  )
  polygon(
    centre_x + c(corner[, 1], -corner[, 1]), centre_y + c(corner[, 2], -corner[, 2]),
    col    = TITLE_BOX_COLOUR,
    border = NA
  )
}

# Draw a curly brace as PowerPoint does. Its two ends lie at the positions
# `ends` along one axis; across that axis the ends, the spine and the tip lie
# at end_side, half way, and at tip_side. Each bend is a quarter of an ellipse.
draw_brace <- function(ends, end_side, tip_side, is_horizontal) {
  bend   <- 4.4
  angle  <- seq(0, pi / 2, length.out = 30)
  middle <- mean(ends)
  spine  <- (end_side + tip_side) / 2

  # First half from the end to the tip; the second half is its mirror image.
  along  <- c(ends[1] + bend * (1 - cos(angle)), middle - bend * (1 - sin(angle)))
  across <- c(end_side + (spine - end_side) * sin(angle), tip_side + (spine - tip_side) * cos(angle))
  along  <- c(along, 2 * middle - rev(along))
  across <- c(across, rev(across))

  if (is_horizontal) {
    lines(along, across, col = ANNOTATION_COLOUR, lwd = line_width(4.7))
  } else {
    lines(across, along, col = ANNOTATION_COLOUR, lwd = line_width(4.7))
  }
}

# Draw a straight line with a filled triangle at its end and, on request, also
# at its start.
draw_arrow <- function(from, to, is_double = FALSE) {
  head_length <- 17
  head_width  <- 16.5
  direction   <- (to - from) / sqrt(sum((to - from)^2))
  normal      <- c(-direction[2], direction[1])

  draw_head <- function(tip, towards) {
    base <- tip - towards * head_length
    polygon(
      rbind(tip, base + normal * head_width / 2, base - normal * head_width / 2),
      col    = ANNOTATION_COLOUR,
      border = NA
    )
  }

  # The line ends inside the triangles, so that their tips stay sharp.
  line_start <- from + is_double * direction * head_length / 2
  line_end   <- to - direction * head_length / 2
  segments(
    line_start[1], line_start[2], line_end[1], line_end[2],
    col = ANNOTATION_COLOUR,
    lwd = line_width(6.2)
  )
  draw_head(to, direction)
  if (is_double) {
    draw_head(from, -direction)
  }
}

# Titles, ranges, braces and arrows, which were added in PowerPoint for the
# paper, at their published positions. The last label on the right is printed
# without its opening parenthesis, as in the paper.
draw_annotations <- function() {
  par(new = TRUE)
  open_strip(CANVAS_WIDTH, CANVAS_HEIGHT)

  draw_rounded_box(659.5, 35.5, width = 476, height = 65, radius = 10.9)
  draw_rounded_box(1892, 730.5, width = 65, height = 476, radius = 10.9)
  text(658, 35, labels = "Before transformation", font = 2)
  text(1893, 731, labels = "After transformation", font = 2, srt = 90)

  # Axis titles and the title of the zoomed window.
  text(929, 1319.5, labels = expression(SMADI[raw]))
  text(18, 731, labels = "SMADI", srt = 90)
  text(1311, 433, labels = "Zoomed window")

  # Ranges of SMADI_raw above the plot and of SMADI on its right.
  text(252, 96.5, labels = "Water/energy-dominant")
  text(252, 146, labels = expression(paste("(", SMADI[raw], " \u2208 [0, 5])")))
  text(1022.5, 96.5, labels = "Vegetation-dominant")
  text(1023, 146, labels = expression(paste("(", SMADI[raw], " \u2208 (5, 40])")))
  text(1780, 481.5, labels = "Vegetation-dominant", srt = 90)
  text(1829.5, 480.5, labels = "(SMADI \u2208 (~0.5, 1.0])", srt = 90)
  text(1780, 983, labels = "Water/energy-dominant", srt = 90)
  text(1829.5, 982, labels = "SMADI \u2208 [0, ~0.5])", srt = 90)

  text(1080, 1144, labels = expression(paste("For ", SMADI[raw], " > 5, ", VCI[lag], " values must be < 0.2,")))
  text(1081.5, 1191.5, labels = "i.e., a usual threshold of severe vegetation stress")

  draw_brace(c(157, 349.5), end_side = 225, tip_side = 172, is_horizontal = TRUE)
  draw_brace(c(349.5, 1698), end_side = 225, tip_side = 172, is_horizontal = TRUE)
  draw_brace(c(225, 738), end_side = 1698, tip_side = 1751, is_horizontal = FALSE)
  draw_brace(c(738, 1224), end_side = 1698, tip_side = 1751, is_horizontal = FALSE)

  draw_arrow(c(360, 912.5), c(928.5, 713.5))
  draw_arrow(c(348.5, 1224), c(1698, 1224), is_double = TRUE)
}

draw_figure <- function() {
  # Lines end exactly at their last point, as in the original figure.
  par(lend = "butt")
  open_strip(CANVAS_WIDTH, CANVAS_HEIGHT)
  draw_main_plot()
  draw_zoomed_window()
  draw_annotations()
}

save_png(
  "fig03_log_transformation.png",
  width     = PIXELS_PER_UNIT * CANVAS_WIDTH,
  height    = PIXELS_PER_UNIT * CANVAS_HEIGHT,
  res       = PIXELS_PER_UNIT * 72,
  pointsize = BASE_TEXT_SIZE,
  draw      = draw_figure
)
