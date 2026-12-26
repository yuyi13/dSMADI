#!/usr/bin/env Rscript
# Script: fig12_smadi_time_series.R
# Objective: Reproduce Fig. 12 of the dSMADI paper: weekly 5 km SMADI, 100 m dSMADI and OzFlux SMADI at CPR, RIG, WHR and YNC from 1 January 2016 to 31 March 2022, with the Pearson correlations (R) and the "Black Summer".
# Author: Yi Yu (with assistance from Claude)
# Created: 2025-09-04
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig12_weekly_smadi.csv
# Outputs: scripts/figures/outputs/fig12_smadi_time_series.png
# Usage: Rscript scripts/figures/fig12_smadi_time_series.R
# Dependencies: base R
# Plotting adapted from the original analysis code: fig_14_smadi_ts.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))

# Geometry in pixels. The four panels keep the size of the original picture
# (1600 x 900 pixels, without the empty right margin that the paper crops), so
# that the original text sizes and line widths apply unchanged. The strips
# hold the axis titles that were added in PowerPoint for the paper.
PANEL_WIDTH  <- 1558
PANEL_HEIGHT <- 225
LEFT_STRIP   <- 36
BOTTOM_STRIP <- 41

# Text sizes relative to the base size that layout() sets for three or more
# rows: the panel text of the original code and the text added for the paper.
PANEL_TEXT_CEX <- 2.5
STRIP_TEXT_CEX <- 3.54

# Time axis of the figure and the "Black Summer" of 2019-2020.
TIME_LIMITS  <- as.Date(c("2016-01-01", "2022-03-31"))
YEAR_TICKS   <- as.Date(c("2016-01-01", "2018-01-01", "2020-01-01", "2022-01-01"))
BLACK_SUMMER <- as.Date(c("2019-11-01", "2020-01-31"))

# NEJM colours with 60% opacity for the two satellite series, grey bars for
# the tower series.
COL_SMADI  <- grDevices::adjustcolor(NEJM_COLOURS[["red"]], alpha.f = 0.6)
COL_DSMADI <- grDevices::adjustcolor(NEJM_COLOURS[["blue"]], alpha.f = 0.6)
COL_OZFLUX <- "grey"

# Legend entries with the Pearson correlation of each satellite series against
# the tower series. Both use the same weeks, those of 2016-2023 with all three
# series, so that the two correlations are directly comparable.
format_legend <- function(weekly) {
  shared   <- weekly[stats::complete.cases(weekly[, c("smadi_5km", "dsmadi_100m", "smadi_ozflux")]), ]
  r_smadi  <- stats::cor(shared$smadi_5km, shared$smadi_ozflux)
  r_dsmadi <- stats::cor(shared$dsmadi_100m, shared$smadi_ozflux)

  c(
    sprintf("SMADI (5 km): R = %.2f (N = %d)", r_smadi, nrow(shared)),
    sprintf("dSMADI (100 m): R = %.2f (N = %d)", r_dsmadi, nrow(shared)),
    "OzFlux SMADI"
  )
}

# Arrow and label of the "Black Summer", which were added in PowerPoint for the
# paper. Positions are pixels from the top-left corner of the first panel.
draw_black_summer_label <- function() {
  x <- grconvertX(LEFT_STRIP + c(1013, 1044, 1054, 1078), from = "device", to = "user")
  y <- grconvertY(c(28, 33.2, 38.4), from = "device", to = "user")

  segments(x[1], y[2], x[2], y[2], col = "red", lwd = 3.5, lend = "butt")
  polygon(x[c(2, 3, 2)], y, col = "red", border = NA)
  text(x[4], y[2], labels = "\u201cBlack Summer\u201d", adj = c(0, 0.5), col = "red", cex = STRIP_TEXT_CEX)
}

# Draw one panel: the tower series as bars, the "Black Summer" as a light red
# band, the two satellite series as lines with points, and the panel label.
draw_panel <- function(weekly, panel_label) {
  plot(
    weekly$week_start, weekly$smadi_ozflux,
    type = "h",
    col  = COL_OZFLUX,
    lwd  = 2.5,
    xlim = TIME_LIMITS,
    ylim = c(0, 1),
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = ""
  )
  axis(1, at = YEAR_TICKS, labels = format(YEAR_TICKS, "%Y"), cex.axis = PANEL_TEXT_CEX)

  # Ticks every 0.2 with labels every 0.4: the original axis left out every
  # other label because the labels overlapped at this text size.
  axis(2, at = seq(0, 1, by = 0.2), labels = FALSE)
  axis(2, at = c(0, 0.4, 0.8), labels = c("0.0", "0.4", "0.8"), tick = FALSE, cex.axis = PANEL_TEXT_CEX)

  # The rectangle extends above the panel and is cut at its frame.
  rect(BLACK_SUMMER[1], 0, BLACK_SUMMER[2], 5, col = grDevices::rgb(1, 0.8, 0.8, 0.6), border = NA)

  lines(weekly$week_start, weekly$smadi_5km, col = COL_SMADI, lwd = 2)
  points(weekly$week_start, weekly$smadi_5km, col = COL_SMADI, pch = 19)
  lines(weekly$week_start, weekly$dsmadi_100m, col = COL_DSMADI, lwd = 2)
  points(weekly$week_start, weekly$dsmadi_100m, col = COL_DSMADI, pch = 19)

  legend("topleft", legend = panel_label, bty = "n", cex = PANEL_TEXT_CEX)
}

# Draw the legend of a panel at a position given as in legend(): a keyword, or
# a date with the height at which the legend starts.
draw_legend <- function(weekly, x, y = NULL) {
  legend(
    x      = x,
    y      = y,
    legend = format_legend(weekly),
    col    = c(COL_SMADI, COL_DSMADI, COL_OZFLUX),
    lty    = c(1, 1, NA),
    lwd    = c(2, 2, NA),
    pch    = c(19, 19, 15),
    bty    = "n",
    cex    = PANEL_TEXT_CEX
  )
}

series            <- utils::read.csv(source_data_path("fig12_weekly_smadi.csv"), stringsAsFactors = FALSE)
series$week_start <- as.Date(series$week_start)
sites             <- c("CPR", "RIG", "WHR", "YNC")

draw_figure <- function() {
  layout(
    cbind(c(1, 1, 1, 1, 0), c(3, 4, 5, 6, 2)),
    widths  = c(LEFT_STRIP, PANEL_WIDTH),
    heights = c(rep(PANEL_HEIGHT, 4), BOTTOM_STRIP)
  )

  # Axis titles shared by the four panels.
  open_strip(LEFT_STRIP, 4 * PANEL_HEIGHT)
  text(16, 2 * PANEL_HEIGHT, labels = "SMADI", srt = 90, cex = STRIP_TEXT_CEX)
  open_strip(PANEL_WIDTH, BOTTOM_STRIP)
  text(800, 25, labels = "Time", cex = STRIP_TEXT_CEX)

  par(mar = c(3, 5, 0.5, 0.58), mgp = c(0, 2, 0))
  for (site_index in seq_along(sites)) {
    weekly <- series[series$site == sites[site_index], ]
    draw_panel(weekly, panel_label = sprintf("(%s) %s", letters[site_index], sites[site_index]))

    # The legend stands beside the panel label at CPR and RIG and in the right
    # corner at WHR and YNC, where the series leave more room.
    if (site_index <= 2) {
      draw_legend(weekly, x = as.Date("2016-06-01"), y = 1.05)
    } else {
      draw_legend(weekly, x = "topright")
    }
    if (site_index == 1) {
      draw_black_summer_label()
    }
  }
}

save_png(
  "fig12_smadi_time_series.png",
  width  = LEFT_STRIP + PANEL_WIDTH,
  height = 4 * PANEL_HEIGHT + BOTTOM_STRIP,
  draw   = draw_figure
)
