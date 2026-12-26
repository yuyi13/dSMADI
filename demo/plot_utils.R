#!/usr/bin/env Rscript
# Script: plot_utils.R
# Objective: Draw the two figures of the demo: the map of one week and the time series of monthly maps.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-26
# Last updated: 2026-12-26
# Inputs: None; demo.R passes the maps.
# Outputs: Helper functions only; plot_weekly_map() and plot_monthly_series() write the PNG file that demo.R names.
# Usage: source(file.path(repo_root, "demo", "plot_utils.R"))
# Dependencies: R package terra

# All positions and sizes are in image pixels, counted from the top left corner
# of the image.

# Colours of the index maps in the paper (ColorBrewer Spectral, reversed), so
# that dry conditions are red.
INDEX_COLOURS <- rev(colorRampPalette(c(
  "#9E0142", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B", "#FFFFBF",
  "#E6F598", "#ABDDA4", "#66C2A5", "#3288BD", "#5E4FA2"
))(64))

FRAME_WIDTH <- 12
LABEL_SIZE  <- 54
TICK_SIZE   <- 48

# ----------------------------------------------------------------------------
# Parts of both figures
# ----------------------------------------------------------------------------

# Open a PNG file with an empty page. The Cairo device writes the exact colours
# of the palette. With 72 pixels per inch, one point of the font is one image
# pixel.
open_page <- function(path, width, height) {
  bitmap_type <- ifelse(isTRUE(capabilities("cairo")), "cairo", getOption("bitmapType"))
  png(path, width = width, height = height, res = 72, family = "Arial", type = bitmap_type)
  par(mar = c(0, 0, 0, 0))
  plot.new()
  plot.window(xlim = c(0, width), ylim = c(height, 0), xaxs = "i", yaxs = "i")
}

# Draw a map without smoothing, so that every 100 m value stays visible. The
# colours divide the range from 0 to 1 into 64 equal classes, as in the paper.
draw_map <- function(layer, left, top, size) {
  index_values <- as.matrix(layer, wide = TRUE)
  colour_class <- pmin(floor(64 * index_values), 63) + 1
  map_colours  <- matrix(INDEX_COLOURS[colour_class], nrow = nrow(index_values))
  rasterImage(as.raster(map_colours), left, top + size, left + size, top, interpolate = FALSE)
}

# Draw a black frame around an area. R counts line widths in 1/96 inch, and the
# image has 72 pixels per inch.
draw_frame <- function(left, top, right, bottom) {
  half_width <- FRAME_WIDTH / 2
  rect(
    left - half_width, bottom + half_width, right + half_width, top - half_width,
    lwd = FRAME_WIDTH * 96 / 72, ljoin = "mitre"
  )
}

# Draw a dashed square with a dash at every corner. Six dashes and five gaps of
# the same length fill each side.
draw_dashed_square <- function(left, top, size) {
  dash  <- size / 11
  start <- 2 * dash * (0:5)
  for (offset in c(0, size)) {
    segments(left + start, top + offset, left + start + dash, top + offset, lwd = 10)
    segments(left + offset, top + start, left + offset, top + start + dash, lwd = 10)
  }
}

# Write text with its baseline at y. A side of 0 starts the text at x, 0.5
# centres it and 1 ends it there.
draw_text <- function(x, y, labels, font_size, side = 0.5) {
  text(x, y, labels, cex = font_size / par("ps"), adj = c(side, 0))
}

# Short names of days and months, independent of the language of the computer.
month_label <- function(day) {
  month.abb[as.integer(format(day, "%m"))]
}

day_label <- function(day) {
  paste(as.integer(format(day, "%d")), month_label(day))
}

# ----------------------------------------------------------------------------
# Step 1: the map of one week
# ----------------------------------------------------------------------------

# Draw the colours from 0 to 1 upwards, with their meaning at both ends.
draw_vertical_colour_bar <- function(left, top, bottom, width) {
  ticks  <- seq(0, 1, by = 0.2)
  tick_y <- bottom - ticks * (bottom - top)
  rasterImage(as.raster(matrix(rev(INDEX_COLOURS), ncol = 1)), left, bottom, left + width, top, interpolate = FALSE)
  rect(left, bottom, left + width, top, lwd = 2)
  segments(left + width, tick_y, left + width + 12, tick_y, lwd = 3)
  draw_text(left + width + 26, tick_y + 17, format(ticks, nsmall = 1), TICK_SIZE, side = 0)
  draw_text(left, top - 34, "Extreme drought", LABEL_SIZE, side = 0)
  draw_text(left, bottom + 70, "No drought", LABEL_SIZE, side = 0)
}

# Draw the weekly index with its dates and a dashed square around the window of
# the time series. A map of 800 image pixels gives eight to each 100 m value.
plot_weekly_map <- function(weekly_layer, week_days, series_window, path) {
  map_left   <- 28
  map_top    <- 28
  map_size   <- 800
  map_right  <- map_left + map_size
  map_bottom <- map_top + map_size

  open_page(path, width = 1300, height = map_bottom + 98)
  on.exit(dev.off())

  draw_map(weekly_layer, map_left, map_top, map_size)
  draw_frame(map_left, map_top, map_right, map_bottom)

  # Both windows are square, so one scale converts degrees to image pixels.
  scale <- map_size / (xmax(weekly_layer) - xmin(weekly_layer))
  draw_dashed_square(
    left = map_left + (xmin(series_window) - xmin(weekly_layer)) * scale,
    top  = map_top + (ymax(weekly_layer) - ymax(series_window)) * scale,
    size = (xmax(series_window) - xmin(series_window)) * scale
  )

  week_label <- paste(day_label(min(week_days)), "to", day_label(max(week_days)), format(max(week_days), "%Y"))
  draw_text(map_left + map_size / 2, map_bottom + 76, week_label, LABEL_SIZE)
  draw_vertical_colour_bar(left = map_right + 58, top = map_top + 74, bottom = map_bottom - 72, width = 48)
}

# ----------------------------------------------------------------------------
# Step 2: the time series of monthly maps
# ----------------------------------------------------------------------------

# Draw the colours from 0 to 1 to the right, with their meaning at both ends.
draw_colour_bar <- function(centre, top, width, height) {
  left  <- centre - width / 2
  ticks <- seq(0, 1, by = 0.2)
  rasterImage(as.raster(matrix(INDEX_COLOURS, nrow = 1)), left, top + height, left + width, top, interpolate = FALSE)
  rect(left, top + height, left + width, top, lwd = 2)
  segments(left + ticks * width, top + height, left + ticks * width, top + height + 12, lwd = 3)
  draw_text(left + ticks * width, top + height + 60, format(ticks, nsmall = 1), TICK_SIZE)
  draw_text(left - 24, top + height / 2 + 19, "No drought", LABEL_SIZE, side = 1)
  draw_text(left + width + 24, top + height / 2 + 19, "Extreme drought", LABEL_SIZE, side = 0)
}

# Draw the monthly maps side by side in one frame, with their months and years.
# A map of 200 image pixels gives five to each 100 m value.
plot_monthly_series <- function(monthly_layers, title, path) {
  months     <- as.Date(paste0(names(monthly_layers), "-01"))
  years      <- format(months, "%Y")
  maps_left  <- 28
  maps_top   <- 136
  map_size   <- 200
  map_gap    <- 3
  map_left   <- maps_left + (seq_along(months) - 1) * (map_size + map_gap)
  map_right  <- map_left + map_size
  map_bottom <- maps_top + map_size
  page_width <- max(map_right) + maps_left

  open_page(path, width = page_width, height = map_bottom + 320)
  on.exit(dev.off())

  draw_text(page_width / 2, 92, title, 84)
  for (month_index in seq_along(months)) {
    draw_map(monthly_layers[[month_index]], map_left[month_index], maps_top, map_size)
  }
  draw_frame(maps_left, maps_top, max(map_right), map_bottom)
  draw_text((map_left + map_right) / 2, map_bottom + 70, month_label(months), LABEL_SIZE)

  # Join the months of one year with a line, and write the year below it.
  for (year in unique(years)) {
    line_x <- c(min(map_left[years == year]) + 8, max(map_right[years == year]) - 8)
    segments(line_x[1], map_bottom + 92, line_x[2], map_bottom + 92, lwd = 4, col = "grey50")
    draw_text(mean(line_x), map_bottom + 146, year, LABEL_SIZE)
  }
  draw_colour_bar(centre = page_width / 2, top = map_bottom + 196, width = 1000, height = 44)
}
