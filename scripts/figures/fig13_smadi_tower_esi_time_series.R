#!/usr/bin/env Rscript
# Script: fig13_smadi_tower_esi_time_series.R
# Objective: Reproduce Fig. 13 of the dSMADI paper: weekly 5 km SMADI, 100 m dSMADI and OzFlux ESI, with AET and PET as bars, at CPR, RIG, WHR and YNC from 1 January 2016 to 31 March 2022, with the signed Spearman correlations (R) and the "Black Summer".
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-07-05
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig13_weekly_smadi_esi.csv
# Outputs: scripts/figures/outputs/fig13_smadi_tower_esi_time_series.png
# Usage: Rscript scripts/figures/fig13_smadi_tower_esi_time_series.R
# Dependencies: base R
# Plotting adapted from the original analysis code: 23_fig13_signed_tower_esi.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))

# Geometry in pixels. The four panels keep the size of the original picture
# (1600 x 900 pixels), so that the original text sizes and line widths apply
# unchanged. The strips hold the axis titles and the key of the bars, which
# were added in PowerPoint for the paper.
PANEL_WIDTH  <- 1600
PANEL_HEIGHT <- 225
LEFT_STRIP   <- 38
RIGHT_STRIP  <- 40
BOTTOM_STRIP <- 40

# Text sizes relative to the base size that layout() sets for three or more
# rows: the panel text of the original code and the text added for the paper.
PANEL_TEXT_CEX <- 2.5
STRIP_TEXT_CEX <- 3.54

# Time axis of the figure and the "Black Summer" of 2019-2020.
TIME_LIMITS  <- as.Date(c("2016-01-01", "2022-03-31"))
BLACK_SUMMER <- as.Date(c("2019-11-01", "2020-01-31"))

# The right axis shows AET and PET from 0 to 10 mm/day over the 0-1 range of
# the indices; higher rates are cut at this limit.
RATE_MAX <- 10

# Half-width of a weekly bar in days.
BAR_HALF_WIDTH <- 2.7

# NEJM colours with 60% opacity.
COL_SMADI  <- grDevices::adjustcolor(NEJM_COLOURS[["red"]], alpha.f = 0.6)
COL_DSMADI <- grDevices::adjustcolor(NEJM_COLOURS[["blue"]], alpha.f = 0.6)
COL_ESI    <- grDevices::adjustcolor(NEJM_COLOURS[["orange"]], alpha.f = 0.6)
COL_AET    <- grDevices::adjustcolor(NEJM_COLOURS[["green"]], alpha.f = 0.6)
COL_PET    <- grDevices::adjustcolor(NEJM_COLOURS[["purple"]], alpha.f = 0.6)

# Two decimals with a true minus sign.
format_correlation <- function(value) {
  sub("-", "\u2212", sprintf("%.2f", value), fixed = TRUE)
}

# Legend entries with the signed Spearman correlation of each satellite series
# against the tower ESI. Both use the same weeks, those with all three series,
# so that the two correlations are directly comparable.
format_legend <- function(weekly) {
  shared   <- weekly[stats::complete.cases(weekly[, c("smadi_5km", "dsmadi_100m", "esi")]), ]
  r_smadi  <- stats::cor(shared$smadi_5km, shared$esi, method = "spearman")
  r_dsmadi <- stats::cor(shared$dsmadi_100m, shared$esi, method = "spearman")

  c(
    sprintf("SMADI (5 km): R = %s (N = %d)", format_correlation(r_smadi), nrow(shared)),
    sprintf("dSMADI (100 m): R = %s (N = %d)", format_correlation(r_dsmadi), nrow(shared)),
    "OzFlux ESI"
  )
}

# Draw AET and PET as one bar per week: AET from zero, and PET from the top of
# AET up to its own value.
draw_flux_bars <- function(weekly) {
  bars    <- weekly[!is.na(weekly$aet) & !is.na(weekly$pet), ]
  pet_top <- pmin(bars$pet, RATE_MAX) / RATE_MAX
  aet_top <- pmin(bars$aet, bars$pet, RATE_MAX) / RATE_MAX
  left    <- bars$week_start - BAR_HALF_WIDTH
  right   <- bars$week_start + BAR_HALF_WIDTH

  rect(left, 0, right, aet_top, col = COL_AET, border = NA)
  rect(left, aet_top, right, pet_top, col = COL_PET, border = NA)
}

# Draw one weekly series as a line with points.
draw_series <- function(week_start, values, colour, line_width) {
  lines(week_start, values, col = colour, lwd = line_width)
  points(week_start, values, col = colour, pch = 19)
}

# Draw one panel: the "Black Summer" as a light red band, the flux bars, the
# three index series, the axes and the panel label.
draw_panel <- function(weekly, panel_label) {
  plot(NA, xlim = TIME_LIMITS, ylim = c(0, 1), xlab = "", ylab = "", axes = FALSE)

  # The rectangle extends above the panel and is cut at its frame.
  rect(BLACK_SUMMER[1], 0, BLACK_SUMMER[2], 5, col = grDevices::rgb(1, 0.8, 0.8, 0.6), border = NA)
  draw_flux_bars(weekly)
  draw_series(weekly$week_start, weekly$esi, COL_ESI, line_width = 2.3)
  draw_series(weekly$week_start, weekly$smadi_5km, COL_SMADI, line_width = 2)
  draw_series(weekly$week_start, weekly$dsmadi_100m, COL_DSMADI, line_width = 2)

  year_ticks <- seq(TIME_LIMITS[1], TIME_LIMITS[2], by = "1 year")
  axis(1, at = year_ticks, labels = format(year_ticks, "%Y"), cex.axis = PANEL_TEXT_CEX)
  axis(2, at = seq(0, 1, by = 0.25), las = 1, cex.axis = PANEL_TEXT_CEX)
  axis(4, at = seq(0, 1, by = 0.25), labels = seq(0, RATE_MAX, length.out = 5), las = 1, cex.axis = PANEL_TEXT_CEX)
  box()

  legend("topleft", legend = panel_label, bty = "n", cex = PANEL_TEXT_CEX)
}

# Draw the legend of a panel at a position given as in legend(): a keyword, or
# a date with the height at which the legend starts.
draw_legend <- function(weekly, x, y = NULL) {
  legend(
    x      = x,
    y      = y,
    legend = format_legend(weekly),
    col    = c(COL_SMADI, COL_DSMADI, COL_ESI),
    lty    = 1,
    lwd    = c(2, 2, 2.3),
    pch    = 19,
    bty    = "n",
    cex    = PANEL_TEXT_CEX
  )
}

# Arrow and label of the "Black Summer", which were added in PowerPoint for the
# paper. Positions are pixels from the top-left corner of the first panel.
draw_black_summer_label <- function() {
  x <- grconvertX(LEFT_STRIP + c(1015, 1046, 1056, 1080), from = "device", to = "user")
  y <- grconvertY(c(26.6, 31.9, 37.1), from = "device", to = "user")

  segments(x[1], y[2], x[2], y[2], col = "red", lwd = 3.5, lend = "butt")
  polygon(x[c(2, 3, 2)], y, col = "red", border = NA)
  text(x[4], y[2], labels = "\u201cBlack Summer\u201d", adj = c(0, 0.5), col = "red", cex = STRIP_TEXT_CEX)
}

# Draw the key of the bars and their unit in the right strip, read upwards.
draw_flux_key <- function() {
  open_strip(RIGHT_STRIP, 4 * PANEL_HEIGHT)
  points(c(19.4, 19.4), c(585, 477.7), pch = 15, cex = STRIP_TEXT_CEX, col = c(COL_AET, COL_PET))
  text(19.4, c(531.2, 422.8, 317.2), labels = c("AET", "PET", "(mm/day)"), srt = 90, cex = STRIP_TEXT_CEX)
}

series            <- utils::read.csv(source_data_path("fig13_weekly_smadi_esi.csv"), stringsAsFactors = FALSE)
series$week_start <- as.Date(series$week_start)
sites             <- c("CPR", "RIG", "WHR", "YNC")

draw_figure <- function() {
  layout(
    cbind(c(1, 1, 1, 1, 0), c(4, 5, 6, 7, 2), c(3, 3, 3, 3, 0)),
    widths  = c(LEFT_STRIP, PANEL_WIDTH, RIGHT_STRIP),
    heights = c(rep(PANEL_HEIGHT, 4), BOTTOM_STRIP)
  )

  # Axis titles shared by the four panels and the key of the bars.
  open_strip(LEFT_STRIP, 4 * PANEL_HEIGHT)
  text(15, 2 * PANEL_HEIGHT, labels = "SMADI & ESI", srt = 90, cex = STRIP_TEXT_CEX)
  open_strip(PANEL_WIDTH, BOTTOM_STRIP)
  text(795.5, 24, labels = "Time", cex = STRIP_TEXT_CEX)
  draw_flux_key()

  par(mar = c(3, 6.6, 0.5, 5.6), mgp = c(0, 2, 0))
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
  "fig13_smadi_tower_esi_time_series.png",
  width  = LEFT_STRIP + PANEL_WIDTH + RIGHT_STRIP,
  height = 4 * PANEL_HEIGHT + BOTTOM_STRIP,
  draw   = draw_figure
)
