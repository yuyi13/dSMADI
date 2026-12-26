#!/usr/bin/env Rscript
# Script: fig17_footprint_illustration.R
# Objective: Draw Fig. 17: the conceptual footprint of a planned flux tower at Narrabri on a 5 km satellite grid (a) and on a 100 m grid (b).
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-07-15
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig17_sentinel2_background.tif (contains modified Copernicus Sentinel data 2024)
# Outputs: scripts/figures/outputs/fig17_footprint_illustration.png
# Usage: Rscript scripts/figures/fig17_footprint_illustration.R
# Dependencies: R package terra

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "composite_utils.R"))

# ----------------------------------------------------------------------------
# Settings
# ----------------------------------------------------------------------------

# Size of the figure and position of the two square panels, in pixels from
# the top-left corner. One pixel is 0.75 points of line width at this
# resolution, so widths in pixels are divided by PIXELS_PER_LWD.
FIGURE_SIZE    <- c(2056, 1068)
PANEL_LEFT     <- c(3, 1043)
PANEL_TOP      <- 56
PANEL_SIZE     <- 1008
PIXELS_PER_LWD <- 0.75

# Text heights in pixels, as cex of the 12-pixel base size.
TITLE_CEX <- 43.9 / 12
LABEL_CEX <- 39.5 / 12
SCALE_CEX <- 39 / 12

# Position of the planned tower (Llara 1 paddock, Narrabri).
TOWER_LON <- 149.8753056
TOWER_LAT <- -30.2625

# Conceptual footprint: an ellipse that starts at the tower, in metres, and
# the direction of its long axis in degrees from north. Weights below
# MIN_WEIGHT are left out.
FOOTPRINT_LENGTH  <- 1300
FOOTPRINT_WIDTH   <- 500
FOOTPRINT_AZIMUTH <- 58 * pi / 180
MIN_WEIGHT        <- 0.015

# Side lengths of the grid cells in metres. The 5 km cell is centred on the
# tower, and the 100 m grid divides it.
COARSE_CELL <- 5000
FINE_CELL   <- 100

NAVY           <- "#042341"
TOWER_COLOUR   <- "#031C36"
FILL_COLOUR    <- "#1971B5"
OUTLINE_COLOUR <- "#003769"
LABEL_OUTLINE  <- "#172C51"
ARROW_COLOUR   <- "#FFE699"

# ----------------------------------------------------------------------------
# Footprint
# ----------------------------------------------------------------------------

# Position (metres east and north of the tower) of a point given by its
# distances along and across the long axis of the footprint.
footprint_position <- function(along, across) {
  cbind(
    east  = along * sin(FOOTPRINT_AZIMUTH) + across * cos(FOOTPRINT_AZIMUTH),
    north = along * cos(FOOTPRINT_AZIMUTH) - across * sin(FOOTPRINT_AZIMUTH)
  )
}

# Conceptual weight of the ground at a position: it falls with the distance
# from the tower and from the long axis, and is 0 outside the ellipse.
footprint_weight <- function(east, north) {
  along  <- east * sin(FOOTPRINT_AZIMUTH) + north * cos(FOOTPRINT_AZIMUTH)
  across <- east * cos(FOOTPRINT_AZIMUTH) - north * sin(FOOTPRINT_AZIMUTH)
  half   <- FOOTPRINT_LENGTH / 2

  is_inside <- ((along - half) / half)^2 + (across / (FOOTPRINT_WIDTH / 2))^2 <= 1
  weight    <- exp(-3.2 * along / FOOTPRINT_LENGTH) * exp(-0.5 * (across / (35 + 0.24 * along))^2)
  ifelse(is_inside, weight, 0)
}

# Weights every 2 m around the tower, from 300 m south-west to 1,400 m
# north-east of it, with the north in the first row.
weight_east  <- seq(-299, 1399, by = 2)
weight_north <- rev(weight_east)
weights      <- outer(weight_north, weight_east, function(north, east) footprint_weight(east, north))

# Largest weight in each 100 m cell; 72 cells lie at least partly inside the
# footprint.
cells <- stats::aggregate(
  c(weights),
  by  = list(
    west  = FINE_CELL * floor(weight_east / FINE_CELL)[col(weights)],
    south = FINE_CELL * floor(weight_north / FINE_CELL)[row(weights)]
  ),
  FUN = max
)
names(cells)[3] <- "weight"
cells           <- cells[cells$weight > MIN_WEIGHT, ]

# ----------------------------------------------------------------------------
# Panels
# ----------------------------------------------------------------------------

# One colour with one or more opacities between 0 and 255.
with_opacity <- function(colour, opacity) {
  levels <- grDevices::col2rgb(colour)
  grDevices::rgb(levels[1], levels[2], levels[3], opacity, maxColorValue = 255)
}

# Open a panel in metres east and north of the tower and draw the image.
open_map <- function(left, background, x_limits, y_limits) {
  open_box(c(left, left + PANEL_SIZE, PANEL_TOP, PANEL_TOP + PANEL_SIZE), FIGURE_SIZE)
  plot.new()
  plot.window(xlim = x_limits, ylim = y_limits, xaxs = "i", yaxs = "i")
  rasterImage(background, x_limits[1], y_limits[1], x_limits[2], y_limits[2], interpolate = TRUE)
}

# Draw several lines or outlines as one path, so that transparent lines do not
# get darker where they cross or touch. Each column of x and y holds the
# points of one line.
draw_path <- function(x, y, colour, width_px) {
  polypath(
    x      = utils::head(c(rbind(x, NA)), -1),
    y      = utils::head(c(rbind(y, NA)), -1),
    col    = NA,
    border = colour,
    lwd    = width_px / PIXELS_PER_LWD
  )
}

# Grid lines across the panel.
draw_grid <- function(spacing, colour, width_px) {
  limits  <- par("usr")
  corner  <- COARSE_CELL / 2
  line_at <- function(from, to) seq(ceiling((from + corner) / spacing), floor((to + corner) / spacing)) * spacing - corner
  east    <- line_at(limits[1], limits[2])
  north   <- line_at(limits[3], limits[4])

  draw_path(
    x        = cbind(rbind(east, east), matrix(limits[1:2], 2, length(north))),
    y        = cbind(matrix(limits[3:4], 2, length(east)), rbind(north, north)),
    colour   = colour,
    width_px = width_px
  )
}

# Three white contours of the footprint with a dark rim.
draw_contours <- function() {
  contours <- data.frame(length = c(1300, 975, 635), width = c(500, 340, 195), width_px = c(3.5, 3, 2.5))
  angle    <- seq(0, 2 * pi, length.out = 240)

  for (k in seq_len(nrow(contours))) {
    ellipse <- footprint_position(
      contours$length[k] / 2 * (1 + cos(angle)),
      contours$width[k] / 2 * sin(angle)
    )
    lines(ellipse, col = with_opacity("#05142D", 150), lwd = (contours$width_px[k] + 2) / PIXELS_PER_LWD)
    lines(ellipse, col = with_opacity("white", 245), lwd = contours$width_px[k] / PIXELS_PER_LWD)
  }
}

# Panel (a): the 5 km cell around the tower and the footprint as a continuous
# surface that is more opaque where the weight is higher.
draw_coarse_panel <- function(background, x_limits, y_limits) {
  open_map(PANEL_LEFT[1], background, x_limits, y_limits)
  half  <- COARSE_CELL / 2
  inset <- half - 18
  rect(-half, -half, half, half, col = with_opacity(FILL_COLOUR, 92), border = NA)
  rect(-inset, -inset, inset, inset, border = with_opacity(OUTLINE_COLOUR, 245), lwd = 6 / PIXELS_PER_LWD, ljoin = "mitre")

  surface <- matrix("transparent", nrow(weights), ncol(weights))
  is_seen <- weights > MIN_WEIGHT
  surface[is_seen] <- with_opacity(FILL_COLOUR, 62 + 150 * weights[is_seen])
  rasterImage(surface, -300, -300, 1400, 1400, interpolate = FALSE)

  draw_grid(COARSE_CELL, with_opacity("#022B4E", 245), width_px = 6)
  draw_contours()
}

# Panel (b): the 100 m cells inside the footprint, more opaque where the
# largest weight in the cell is higher, and the 100 m grid.
draw_fine_panel <- function(background, x_limits, y_limits) {
  open_map(PANEL_LEFT[2], background, x_limits, y_limits)
  rect(
    cells$west, cells$south, cells$west + FINE_CELL, cells$south + FINE_CELL,
    col = with_opacity(FILL_COLOUR, 74 + 142 * sqrt(cells$weight)), border = NA
  )
  draw_path(
    x        = rbind(cells$west, cells$west + FINE_CELL, cells$west + FINE_CELL, cells$west),
    y        = rbind(cells$south, cells$south, cells$south + FINE_CELL, cells$south + FINE_CELL),
    colour   = with_opacity(OUTLINE_COLOUR, 235),
    width_px = 2.5
  )
  draw_grid(FINE_CELL, with_opacity("#032C4C", 175), width_px = 1)
  draw_contours()
}

# ----------------------------------------------------------------------------
# Symbols and labels, in pixels from the top-left corner of the figure
# ----------------------------------------------------------------------------

# Rectangle with rounded corners.
draw_rounded_box <- function(left, top, width, height, radius, fill, outline, width_px) {
  turn <- seq(0, 90, by = 10) * pi / 180
  x    <- c(
    left + radius * (1 - cos(turn)), left + width - radius * (1 - sin(turn)),
    left + width - radius * (1 - cos(turn)), left + radius * (1 - sin(turn))
  )
  y    <- c(
    top + radius * (1 - sin(turn)), top + radius * (1 - cos(turn)),
    top + height - radius * (1 - sin(turn)), top + height - radius * (1 - cos(turn))
  )
  polygon(x, y, col = fill, border = outline, lwd = width_px / PIXELS_PER_LWD)
}

# Lattice tower with a wind sensor on a side arm, 120 pixels high. The circle
# marks the exact position of the tower.
draw_flux_tower <- function(x, y) {
  symbols(
    x, y,
    circles = 10,
    inches  = FALSE,
    add     = TRUE,
    bg      = with_opacity("white", 225),
    fg      = TOWER_COLOUR,
    lwd     = 2.5 / PIXELS_PER_LWD
  )
  axis_x <- x - 4.4
  base_y <- y + 2

  # Dark body: legs and mast, side arm, sensor.
  polygon(
    axis_x + c(-12.5, -4, -3.2, -3.2, 3.2, 3.2, 4, 12.5),
    base_y - c(0, 96, 104, 119, 119, 104, 96, 0),
    col = TOWER_COLOUR, border = NA
  )
  rect(axis_x, base_y - 97, axis_x + 22, base_y - 105, col = TOWER_COLOUR, border = NA)
  rect(axis_x + 12.5, base_y - 96, axis_x + 22, base_y - 115, col = TOWER_COLOUR, border = NA)

  # Light lines: legs, bars and braces between the legs, mast, arm, sensor.
  heights <- c(1, 20, 34, 46, 56, 66, 75, 84)
  halves  <- 10 - 8.8 * heights / 101
  lower   <- seq_len(length(heights) - 1)
  segments(axis_x + c(-10, 10), base_y, axis_x + c(-1.2, 1.2), base_y - 101, col = "white", lwd = 1.6)
  segments(axis_x - halves[-1], base_y - heights[-1], axis_x + halves[-1], base_y - heights[-1], col = "white", lwd = 1.2)
  segments(axis_x - halves[lower], base_y - heights[lower], axis_x + halves[-1], base_y - heights[-1], col = "grey75", lwd = 0.8)
  segments(axis_x + halves[lower], base_y - heights[lower], axis_x - halves[-1], base_y - heights[-1], col = "grey75", lwd = 0.8)
  segments(axis_x, base_y - 101, axis_x, base_y - 117, col = "white", lwd = 1.2)
  segments(axis_x, base_y - 101, axis_x + 18, base_y - 101, col = "white", lwd = 1.6)
  segments(axis_x + 18, base_y - 98, axis_x + 18, base_y - 110, col = "white", lwd = 1.2)
  segments(axis_x + c(15.5, 20.5), base_y - 106, axis_x + c(15.5, 20.5), base_y - 111, col = "white", lwd = 1)
}

# Scale bar of 2 km in four parts, in the lower left corner of a panel.
draw_scale_bar <- function(panel_left, x_limits) {
  length_px <- 2000 / diff(x_limits) * PANEL_SIZE
  left      <- panel_left + 55
  top       <- PANEL_TOP + 870.5
  edges     <- left + seq(0, 1, by = 0.25) * length_px

  draw_rounded_box(
    left - 30, top - 46, length_px + 90, 165,
    radius   = 14,
    fill     = with_opacity("white", 225),
    outline  = with_opacity(NAVY, 210),
    width_px = 3
  )
  rect(edges[1:4], top, edges[2:5], top + 32, col = c(NAVY, "white", NAVY, "white"), border = NAVY, lwd = 3.5 / PIXELS_PER_LWD)
  text(edges[c(1, 3, 5)], top + 68, labels = c("0", "1", "2 km"), font = 2, cex = SCALE_CEX, col = NAVY)
}

# Label, its arrow to the footprint and the wind arrow of one panel. shift is
# the distance of the arrows from those of panel (a).
draw_label <- function(box_left, box_top, label_lines, arrow_x, arrow_y, shift) {
  draw_rounded_box(
    box_left, box_top, 376, 113,
    radius   = 19,
    fill     = "#F2F2F2",
    outline  = LABEL_OUTLINE,
    width_px = 3.3
  )
  text(box_left + 188, box_top + c(36, 84), labels = label_lines, font = 2, cex = LABEL_CEX)
  draw_arrow(arrow_x, arrow_y, arrow_x, 402, colour = ARROW_COLOUR, lwd = 6.6 / PIXELS_PER_LWD, head = 20)
  draw_arrow(
    shift + 510, 696, shift + 651, 592.5,
    colour = ARROW_COLOUR, lwd = 6.6 / PIXELS_PER_LWD, head = 20
  )
  text(shift + 602, 681, labels = "Wind", srt = 35, font = 2, cex = LABEL_CEX, col = ARROW_COLOUR)
}

draw_annotations <- function(x_limits, y_limits) {
  open_overlay(FIGURE_SIZE)
  text(
    c(534, 1519), 24,
    labels = c("(a) Moderate-resolution satellite grid (5 km)", "(b) Fine-resolution satellite grids (100 m)"),
    cex    = TITLE_CEX
  )

  for (panel_left in PANEL_LEFT) {
    draw_flux_tower(
      panel_left - x_limits[1] / diff(x_limits) * PANEL_SIZE,
      PANEL_TOP + y_limits[2] / diff(y_limits) * PANEL_SIZE
    )
    draw_scale_bar(panel_left, x_limits)
    rect(
      panel_left + 2, PANEL_TOP + 2, panel_left + PANEL_SIZE - 2, PANEL_TOP + PANEL_SIZE - 2,
      border = NAVY, lwd = 4 / PIXELS_PER_LWD
    )
  }

  # The labels keep the wording of the published figure.
  draw_label(392, 289, c("Conceptual flux", "tower footprint"), arrow_x = 580.5, arrow_y = 459.5, shift = 0)
  draw_label(1474, 288, c("Flux footprint-", "weighed pixels"), arrow_x = 1661.5, arrow_y = 443.5, shift = 1049)
  draw_north_arrow(left = 1948, top = 104, height = 163)
}

# ----------------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------------

background <- terra::rast(source_data_path("fig17_sentinel2_background.tif"))
tower      <- terra::project(cbind(TOWER_LON, TOWER_LAT), from = "EPSG:4326", to = terra::crs(background))
bounds     <- as.vector(terra::ext(background))
x_limits   <- bounds[1:2] - tower[1]
y_limits   <- bounds[3:4] - tower[2]
colours    <- level_colours(background)

draw_figure <- function() {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  draw_coarse_panel(colours, x_limits, y_limits)
  draw_fine_panel(colours, x_limits, y_limits)
  draw_annotations(x_limits, y_limits)
}

save_png("fig17_footprint_illustration.png", width = FIGURE_SIZE[1], height = FIGURE_SIZE[2], draw = draw_figure)
message("Highlighted 100 m cells: ", nrow(cells))
