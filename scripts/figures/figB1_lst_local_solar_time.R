#!/usr/bin/env Rscript
# Script: figB1_lst_local_solar_time.R
# Objective: Draw Fig. B1: Himawari-8 land surface temperature (LST) of 6 February 2016 at 00:00 UTC, the time difference between 00:00 UTC and 10:00 local solar time, and the LST composite at 10:00 local solar time.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2025-12-14
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figB1_lst_maps.tif; ancillary/australia_coastline.geojson
# Outputs: scripts/figures/outputs/figB1_lst_local_solar_time.png
# Usage: Rscript scripts/figures/figB1_lst_local_solar_time.R
# Dependencies: R packages terra, viridisLite

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "composite_utils.R"))

# Size of the figure and position of the three maps, in pixels from the
# top-left corner. The maps are 1.5 times as large as in the original PNG, so
# its line widths are multiplied by the same factor.
FIGURE_SIZE <- c(1813, 737)
MAP_LEFT    <- c(4, 607, 1211)
MAP_TOP     <- 43
MAP_WIDTH   <- 598
MAP_HEIGHT  <- 568
LINE_SCALE  <- 1.5

# Text heights in pixels, expressed as cex of the 12-pixel base size: map
# titles and note, tick labels and titles of the colour bars.
TITLE_CEX <- 29 / 12
LABEL_CEX <- 26 / 12
KEY_CEX   <- 30 / 12

# Colour classes of the original maps: LST from 270 to 330 K and the time
# difference from -1200 to 9600 seconds, both in 64 steps.
LST_ZLIM     <- c(270, 330)
TIME_ZLIM    <- c(-1200, 9600)
MAP_COLOURS  <- temperature_ramp(64)
TIME_COLOURS <- rev(viridisLite::viridis(64))

# Colours of the published LST colour bar. They follow the ramp of the maps,
# but were read from a picture of the first colour bar, so single colours
# differ slightly from MAP_COLOURS.
LST_KEY_COLOURS <- c(
  "#FEFFFC", "#DFDEEE", "#C0BEDF", "#9F9CCE", "#817EBF", "#635EAF", "#453F9E", "#2C2192",
  "#1D0A86", "#1C0985", "#1C0985", "#1C0986", "#1C0986", "#1C0986", "#1C0986", "#1C0986",
  "#1C0A87", "#200C94", "#240FA3", "#2810B1", "#2C13C1", "#3116D1", "#3518DE", "#391BED",
  "#3D21F6", "#4034F2", "#494FF3", "#566DF2", "#658AF5", "#76A9F7", "#89CAF8", "#9BE7FE",
  "#A3F7EC", "#A4F5D4", "#A8F6B7", "#B1F79D", "#BCF882", "#CEF871", "#DEFA60", "#F1FB5B",
  "#F7F658", "#F5EC55", "#F0E352", "#EDD74D", "#EACE4A", "#E7C246", "#E3B742", "#E1AD3F",
  "#DE9F3B", "#D88B35", "#D67D30", "#D36E2B", "#D06028", "#D15625", "#D04E23", "#D14B23",
  "#C64721", "#BA421E", "#AB3C1A", "#A13819", "#943316", "#882E14", "#7D2A11", "#73260F"
)

# Local mean solar time runs ahead of UTC by this many minutes per degree of
# longitude (value of the R package streamMetabolizer, used for the LST
# composites), so 00:00 UTC is 10:00 local solar time at 150.41 degrees east.
MINUTES_PER_DEGREE <- 3.989
MERIDIAN_10_AM     <- 150.41

# Seconds after 00:00 UTC at which the local solar time is 10:00.
seconds_to_10_am <- function(longitude) {
  10 * 3600 - MINUTES_PER_DEGREE * 60 * longitude
}

# Draw one map with the coastline and the meridian at which 00:00 UTC is
# 10:00 local solar time.
draw_map <- function(layer, left, coastline, ...) {
  open_box(c(left, left + MAP_WIDTH, MAP_TOP, MAP_TOP + MAP_HEIGHT), FIGURE_SIZE)
  draw_layer(layer, ...)
  terra::lines(coastline, lwd = LINE_SCALE)
  abline(v = MERIDIAN_10_AM, col = "red", lty = "dashed", lwd = 2 * LINE_SCALE)
}

lst_maps  <- terra::rast(source_data_path("figB1_lst_maps.tif"))
coastline <- read_coastline()

# The time difference depends on longitude only, so it is computed here on
# the grid of the LST maps.
time_difference                <- terra::rast(lst_maps[[1]])
terra::values(time_difference) <- seconds_to_10_am(terra::xFromCell(time_difference, seq_len(terra::ncell(time_difference))))

draw_figure <- function() {
  plot.new()

  draw_map(lst_maps[["lst_0000_utc"]], MAP_LEFT[1], coastline, col = MAP_COLOURS, zlim = LST_ZLIM)
  draw_map(time_difference, MAP_LEFT[2], coastline, col = TIME_COLOURS, zlim = TIME_ZLIM)
  draw_map(lst_maps[["lst_1000_local"]], MAP_LEFT[3], coastline, col = MAP_COLOURS, zlim = LST_ZLIM)

  # Titles, the note on the meridian and the two colour bars.
  open_overlay(FIGURE_SIZE)
  text(
    c(303, 906, 1509), 17,
    labels = c(
      "(a) Himawari-8 LST (00:00 UTC)",
      "(b) Longitudinal time difference",
      "(c) Himawari-8 LST (10:00 local solar time)"
    ),
    cex    = TITLE_CEX
  )
  text(
    335, c(512, 541, 570),
    labels = c(paste(MERIDIAN_10_AM, "\u00B0E"), "(where 00:00 UTC =", "10:00 local solar time)"),
    adj    = c(1, 0.5),
    cex    = TITLE_CEX,
    col    = "red"
  )
  draw_arrow(549, 543, 351, 543, colour = "red", lwd = 4, head = 14.5)

  text(c(599, 1221), 642, labels = c("LST (K)", "Time difference (sec)"), cex = KEY_CEX)
  draw_colour_bar(
    x_range     = c(315, 882),
    y_range     = c(669, 685),
    colours     = LST_KEY_COLOURS,
    zlim        = LST_ZLIM,
    ticks       = seq(270, 330, by = 10),
    cex         = LABEL_CEX,
    tick_length = 16,
    label_gap   = 38
  )
  draw_colour_bar(
    x_range     = c(938, 1504),
    y_range     = c(669, 685),
    colours     = TIME_COLOURS,
    zlim        = TIME_ZLIM,
    ticks       = seq(0, 8000, by = 2000),
    cex         = LABEL_CEX,
    tick_length = 16,
    label_gap   = 38
  )
}

save_png("figB1_lst_local_solar_time.png", width = FIGURE_SIZE[1], height = FIGURE_SIZE[2], draw = draw_figure)
