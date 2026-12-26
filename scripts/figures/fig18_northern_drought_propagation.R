#!/usr/bin/env Rscript
# Script: fig18_northern_drought_propagation.R
# Objective: Draw Fig. 18: weekly SMADI, dSMADI, tower SMADI and evaporation at three Northern Hemisphere sites from 2016 to 2023, with monthly 100 m dSMADI maps and a true-colour image of one drought year per site.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-08-19
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig18_weekly_series.csv, fig18_monthly_dsmadi_<site>.tif, fig18_true_colour_<site>.tif
# Outputs: scripts/figures/outputs/fig18_northern_drought_propagation.png
# Usage: Rscript scripts/figures/fig18_northern_drought_propagation.R
# Dependencies: R package terra

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "composite_utils.R"))

# ----------------------------------------------------------------------------
# Settings
# ----------------------------------------------------------------------------

# The original figure measured 24 x 24 inches at 300 dpi. It is drawn here at
# 100 dpi, with a strip of 146 pixels below for the colour bar. All text
# sizes, line widths and margins are those of the original.
FIGURE_SIZE  <- c(2400, 2546)
RESOLUTION   <- 100
STRIP_HEIGHT <- 146

# Sites with the year of the maps.
EVENTS <- data.frame(
  site_id = c("US-Mo3", "CH-Oe2", "CN-Dmn"),
  year    = c(2023, 2022, 2021)
)

PLOT_START      <- as.Date("2016-01-01")
PLOT_END        <- as.Date("2023-12-31")
EVAPORATION_MAX <- 8

SMADI_COLOUR  <- grDevices::adjustcolor(NEJM_COLOURS[["red"]], alpha.f = 0.6)
DSMADI_COLOUR <- grDevices::adjustcolor(NEJM_COLOURS[["blue"]], alpha.f = 0.6)
TOWER_COLOUR  <- grDevices::adjustcolor(NEJM_COLOURS[["orange"]], alpha.f = 0.6)
AET_COLOUR    <- grDevices::adjustcolor(NEJM_COLOURS[["green"]], alpha.f = 0.6)
PET_COLOUR    <- grDevices::adjustcolor(NEJM_COLOURS[["purple"]], alpha.f = 0.6)
EVENT_COLOUR  <- grDevices::rgb(1, 0.8, 0.8, alpha = 0.6)

# Reversed Spectral ramp from 0 to 1, so that dry conditions are red.
MAP_COLOURS <- rev(spectral_ramp(100))

# ----------------------------------------------------------------------------
# Weekly series
# ----------------------------------------------------------------------------

# Bars of the weekly evaporation behind the lines: actual evapotranspiration
# (AET), and on top of it the rest up to potential evapotranspiration (PET).
# AET is cut at PET, as in the published figure.
draw_evaporation_bars <- function(series) {
  series <- series[is.finite(series$aet_mm_day) & is.finite(series$pet_mm_day), ]
  pet    <- pmin(pmax(series$pet_mm_day, 0), EVAPORATION_MAX)
  aet    <- pmin(pmax(series$aet_mm_day, 0), pet)
  left   <- series$week - 2.7
  right  <- series$week + 2.7

  rect(left, 0, right, aet / EVAPORATION_MAX, col = AET_COLOUR, border = NA)
  rect(left, aet / EVAPORATION_MAX, right, pet / EVAPORATION_MAX, col = PET_COLOUR, border = NA)
}

# Title and key in one line above the series. Positions are shares of the
# plotted period.
draw_time_header <- function(title, key_labels) {
  x_at       <- function(share) as.numeric(PLOT_START) + share * as.numeric(PLOT_END - PLOT_START)
  y          <- 1.205
  key_start  <- c(0.155, 0.405, 0.665, 0.850, 0.935)
  line_start <- key_start[1:3]
  colours    <- c(SMADI_COLOUR, DSMADI_COLOUR, TOWER_COLOUR, AET_COLOUR, PET_COLOUR)

  text(x_at(0.012), y, labels = title, adj = c(0, 0.5), font = 2, cex = 4.4)
  segments(x_at(line_start), y, x_at(line_start + 0.022), y, col = colours[1:3], lwd = c(3.6, 3.6, 3.9))
  points(x_at(line_start + 0.011), rep(y, 3), col = colours[1:3], pch = 19, cex = 3)
  points(x_at(key_start[4:5] + 0.0065), rep(y, 2), col = colours[4:5], pch = 15, cex = 3)
  text(x_at(key_start + 0.029), y, labels = key_labels, adj = c(0, 0.5), cex = 3.2)
}

# Weekly series of one site. The correlations with the tower SMADI use the
# weeks in which all three series have a value.
draw_time_panel <- function(series, event, letter) {
  complete <- stats::complete.cases(series[, c("moderate_smadi", "highres_smadi", "tower_smadi")])
  r_smadi  <- stats::cor(series$moderate_smadi[complete], series$tower_smadi[complete])
  r_dsmadi <- stats::cor(series$highres_smadi[complete], series$tower_smadi[complete])

  par(mar = c(3.5, 10.5, 0.15, 10.5), mgp = c(0, 1.7, 0))
  plot(
    series$week,
    series$moderate_smadi,
    type = "n",
    xlim = c(PLOT_START, PLOT_END),
    ylim = c(0, 1.38),
    xlab = "",
    ylab = "",
    axes = FALSE,
    xaxs = "i",
    yaxs = "i"
  )

  # The shaded box marks the year of the maps.
  rect(
    as.Date(paste0(event$year, "-01-01")), 0, as.Date(paste0(event$year, "-12-31")), 1,
    col = EVENT_COLOUR, border = NA
  )
  draw_evaporation_bars(series)

  # The tower SMADI is drawn within 0 to 1.
  tower_smadi <- pmin(pmax(series$tower_smadi, 0), 1)
  lines(series$week, tower_smadi, col = TOWER_COLOUR, lwd = 2.3)
  points(series$week, tower_smadi, col = TOWER_COLOUR, pch = 19, cex = 1.3)
  lines(series$week, series$moderate_smadi, col = SMADI_COLOUR, lwd = 2)
  points(series$week, series$moderate_smadi, col = SMADI_COLOUR, pch = 19, cex = 1.3)
  lines(series$week, series$highres_smadi, col = DSMADI_COLOUR, lwd = 2)
  points(series$week, series$highres_smadi, col = DSMADI_COLOUR, pch = 19, cex = 1.3)

  draw_time_header(
    title      = sprintf("(%s) %s", letter, event$site_id),
    key_labels = c(
      sprintf("SMADI: R = %.2f (N = %d)", r_smadi, sum(complete)),
      sprintf("dSMADI: R = %.2f (N = %d)", r_dsmadi, sum(complete)),
      "FLUXNET SMADI", "AET", "PET"
    )
  )

  axis.Date(1, at = seq(PLOT_START, as.Date("2024-01-01"), by = "1 year"), format = "%Y", cex.axis = 3.2)
  axis(2, at = seq(0, 1, by = 0.25), labels = c("", "0.25", "0.50", "0.75", "1.00"), las = 1, cex.axis = 3.2)
  axis(4, at = seq(0, 8, by = 2) / EVAPORATION_MAX, labels = seq(0, 8, by = 2), las = 1, cex.axis = 3.2)
  mtext("SMADI", side = 2, line = 7.8, cex = 2.4, xpd = NA)
  mtext(expression("AET & PET (mm day"^{-1} * ")"), side = 4, line = 6.6, cex = 2.4, xpd = NA)
  box()
}

# ----------------------------------------------------------------------------
# Maps
# ----------------------------------------------------------------------------

# Colours of a monthly dSMADI map; cells without a value are white.
map_colours <- function(layer) {
  values  <- terra::as.matrix(layer, wide = TRUE)
  classes <- findInterval(values, seq(0, 1, length.out = length(MAP_COLOURS) + 1), all.inside = TRUE)
  colours <- matrix(MAP_COLOURS[classes], nrow = nrow(values))
  colours[is.na(values)] <- "#FFFFFF"
  colours
}

# Draw one image below its title. The panel is slightly taller than the square
# image, and the frame encloses the whole panel.
draw_map_panel <- function(layer, colours, title, title_font, frame_colour, frame_lwd) {
  bounds <- as.vector(terra::ext(layer))
  par(mar = c(0, 0, 3.6, 0))
  plot.new()
  plot.window(xlim = bounds[1:2], ylim = bounds[3:4], xaxs = "i", yaxs = "i", asp = 1)
  rasterImage(colours, bounds[1], bounds[3], bounds[2], bounds[4], interpolate = FALSE)
  title(main = title, line = 0.75, cex.main = 3.2, font.main = title_font, xpd = NA)
  box(col = frame_colour, lwd = frame_lwd)
}

# Twelve monthly dSMADI maps and the true-colour image of one site.
draw_map_row <- function(site_id) {
  monthly     <- terra::rast(source_data_path(paste0("fig18_monthly_dsmadi_", site_id, ".tif")))
  true_colour <- terra::rast(source_data_path(paste0("fig18_true_colour_", site_id, ".tif")))

  for (month in seq_len(12)) {
    draw_map_panel(
      monthly[[month]],
      map_colours(monthly[[month]]),
      title        = month.abb[month],
      title_font   = 1,
      frame_colour = "#6B6B6B",
      frame_lwd    = 0.6
    )
  }
  draw_map_panel(
    true_colour,
    level_colours(true_colour),
    title        = "True colour",
    title_font   = 2,
    frame_colour = "#111111",
    frame_lwd    = 2.4
  )
}

# ----------------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------------

# Three blocks of rows, one per site: the weekly series over the whole width,
# a narrow gap, the 12 maps with the true-colour image on the right, and a
# spacer (not needed after the last site). Zeros stay empty.
open_layout <- function() {
  site_rows <- lapply(seq_len(nrow(EVENTS)), function(k) {
    first <- (k - 1) * 14 + 1
    rbind(rep(first, 14), rep(0, 14), c(first + seq_len(12), 0, first + 13), rep(0, 14))
  })
  layout(
    do.call(rbind, site_rows)[-12, ],
    widths  = c(rep(1, 12), 0.16, 1),
    heights = rep(c(1.85, 0.027, 0.92, 0.18), 3)[-12]
  )

  # A line of outer margin is 0.2 inches times the text scale that layout()
  # sets; the lower margin also holds the strip with the colour bar.
  line_height <- 0.2 * RESOLUTION * par("cex")
  par(oma = c(0.8 + STRIP_HEIGHT / line_height, 1.2, 0.8, 1.2))
}

# Red arrow of the drought labels.
draw_red_arrow <- function(x_from, y_from, x_to, y_to) {
  draw_arrow(x_from, y_from, x_to, y_to, colour = "red", lwd = 3.7, head = 12)
}

# Colour bar, drought labels and arrows, which were added in PowerPoint. The
# positions are pixels from the top-left corner of the figure.
draw_annotations <- function() {
  open_overlay(FIGURE_SIZE)

  text(
    c(1904, 1642, 1382), c(153, 960, 1766),
    labels = c("2023 Missouri Drought", "2022 European Drought", "2021 Heihe Basin Drought"),
    adj    = c(1, 0.5),
    cex    = 2.49,
    col    = "red"
  )
  draw_red_arrow(1984, 153.5, 1923, 153.5)
  draw_red_arrow(1723, 961, 1661, 961)
  draw_red_arrow(1462, 1767, 1400, 1767)
  draw_red_arrow(2126, 468, 2126, 530)
  draw_red_arrow(1861, 1277, 1861, 1339)
  draw_red_arrow(1599, 2086, 1599, 2148)

  text(1200, 2423, labels = "dSMADI", cex = 2.12)
  draw_colour_bar(
    x_range     = c(502, 1899),
    y_range     = c(2449, 2490),
    colours     = MAP_COLOURS,
    zlim        = c(0, 1),
    ticks       = seq(0, 1, by = 0.25),
    labels      = sprintf("%.2f", seq(0, 1, by = 0.25)),
    cex         = 2.12,
    tick_length = 14,
    label_gap   = 30
  )
}

weekly      <- utils::read.csv(source_data_path("fig18_weekly_series.csv"), stringsAsFactors = FALSE)
weekly$week <- as.Date(weekly$week)

draw_figure <- function() {
  open_layout()
  for (k in seq_len(nrow(EVENTS))) {
    draw_time_panel(weekly[weekly$site_id == EVENTS$site_id[k], ], EVENTS[k, ], letters[k])
    draw_map_row(EVENTS$site_id[k])
  }
  draw_annotations()
}

save_png(
  "fig18_northern_drought_propagation.png",
  width  = FIGURE_SIZE[1],
  height = FIGURE_SIZE[2],
  draw   = draw_figure,
  res    = RESOLUTION
)
