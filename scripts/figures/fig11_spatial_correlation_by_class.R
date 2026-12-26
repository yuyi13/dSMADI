#!/usr/bin/env Rscript
# Script: fig11_spatial_correlation_by_class.R
# Objective: Reproduce Fig. 11 of the dSMADI paper: signed spatial Spearman correlation (R) between weekly dSMADI and ECOSTRESS ESI in 31 scenes between 2018 and 2023 for rainfed cropland, irrigated cropland and non-crop land over (a) the YNC tile and (b) the irrigation window titled CIA, with the austral seasons shaded.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-03-18
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig11_spatial_correlations_by_class.csv
# Outputs: scripts/figures/outputs/fig11_spatial_correlation_by_class.png
# Usage: Rscript scripts/figures/fig11_spatial_correlation_by_class.R
# Dependencies: base R
# Plotting adapted from the original analysis code: 24_fig11_signed_spatial.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "raincloud_utils.R"))

# Size and resolution of the original picture; the resolution sets the size of
# all text and lines.
DEVICE_WIDTH  <- 2800
DEVICE_HEIGHT <- 1790
DEVICE_RES    <- 200

# Text sizes: axis labels, dates and keys of the original picture, and the
# panel titles and axis titles that were 18-point text boxes on the slide.
AXIS_TEXT_CEX  <- 1.25
SLIDE_TEXT_CEX <- 1.84

# Cropland classes with their colours at half opacity.
CLASS_LABELS  <- c(rainfed = "Rainfed", irrigated = "Irrigated", non_crop = "Non-crop")
CLASS_COLOURS <- c(
  rainfed   = with_alpha(NEJM_COLOURS[["red"]], 0.5),
  irrigated = with_alpha(NEJM_COLOURS[["blue"]], 0.5),
  non_crop  = with_alpha(NEJM_COLOURS[["yellow"]], 0.5)
)

# Shading of the austral seasons; autumn and spring share one shading.
SEASON_LABELS <- c(
  summer     = "Summer (Dec\u2013Feb)",
  transition = "Autumn or spring (Mar\u2013May, Sep\u2013Nov)",
  winter     = "Winter (Jun\u2013Aug)"
)
SEASON_COLOURS <- c(
  summer     = with_alpha(NEJM_COLOURS[["orange"]], 0.16),
  transition = with_alpha(NEJM_COLOURS[["green"]], 0.11),
  winter     = with_alpha(NEJM_COLOURS[["slate"]], 0.26)
)

# Season of each date, as a name of SEASON_LABELS.
season_of <- function(dates) {
  month_number <- as.integer(format(dates, "%m"))
  ifelse(month_number %in% c(12, 1, 2), "summer", ifelse(month_number %in% 6:8, "winter", "transition"))
}

# Dates as "03 Aug 2018", with English month names in every locale.
date_label <- function(dates) {
  paste(format(dates, "%d"), month.abb[as.integer(format(dates, "%m"))], format(dates, "%Y"))
}

# Correlations of one region as a matrix with a row per class and a column per
# scene.
to_matrix <- function(region_df, classes, dates) {
  cell_id <- outer(classes, as.character(dates), paste)
  matrix(
    region_df$rho_full[match(cell_id, paste(region_df$class_label, region_df$date))],
    nrow     = length(classes),
    dimnames = list(classes, date_label(dates))
  )
}

# One panel: a group of bars per scene over the shaded seasons.
draw_panel <- function(correlations, seasons, title, show_dates) {
  # The plot region spans the scene bands exactly, without a blank strip beside
  # the first and the last scene.
  no_names  <- rep("", ncol(correlations))
  bar_x     <- barplot(correlations, beside = TRUE, plot = FALSE)
  scene_x   <- colMeans(bar_x)
  half_band <- (scene_x[2] - scene_x[1]) / 2
  x_limits  <- c(scene_x[1] - half_band, scene_x[length(scene_x)] + half_band)

  # The first call only sets up the coordinates, so that the shading and the
  # grid lines lie behind the bars.
  barplot(
    correlations,
    beside    = TRUE,
    col       = NA,
    border    = NA,
    xlim      = x_limits,
    ylim      = c(-0.8, 0.8),
    xaxs      = "i",
    yaxt      = "n",
    names.arg = no_names,
    ylab      = ""
  )
  usr <- par("usr")

  # Each run of scenes of the same season is shaded as one rectangle.
  for (season in names(SEASON_COLOURS)) {
    runs       <- rle(seasons == season)
    run_ends   <- cumsum(runs$lengths)
    run_starts <- run_ends - runs$lengths + 1
    for (run in which(runs$values)) {
      rect(
        scene_x[run_starts[run]] - half_band, usr[3], scene_x[run_ends[run]] + half_band, usr[4],
        col    = SEASON_COLOURS[[season]],
        border = NA
      )
    }
  }
  abline(h = seq(-0.8, 0.8, 0.2), col = "grey88", lwd = 0.6)

  barplot(
    correlations,
    beside    = TRUE,
    col       = CLASS_COLOURS[rownames(correlations)],
    border    = BOX_COLOUR,
    yaxt      = "n",
    names.arg = no_names,
    add       = TRUE,
    lwd       = 0.6
  )
  segments(x_limits[1], 0, x_limits[2], 0, col = BOX_COLOUR, lend = 1)
  minus_axis(2, seq(-0.8, 0.8, 0.4))
  if (show_dates) {
    text(scene_x, usr[3] - 0.06, colnames(correlations), srt = 45, adj = c(1, 1), xpd = NA, cex = AXIS_TEXT_CEX * 0.9)
  }

  # Panel title and axis title at their positions on the slide: the title starts
  # at the left edge of the panel, 31 pixels above it, and the axis title is
  # centred on the panel, 110 pixels to its left.
  pixel_x <- diff(grconvertX(c(0, 1) / DEVICE_WIDTH, "ndc", "user"))
  pixel_y <- diff(grconvertY(c(0, 1) / DEVICE_HEIGHT, "ndc", "user"))
  text(usr[1], usr[4] + 31 * pixel_y, title, adj = c(0, 0), xpd = NA, cex = SLIDE_TEXT_CEX)
  text(usr[1] - 110 * pixel_x, mean(usr[3:4]), "R", srt = 90, adj = c(0.5, 0), xpd = NA, cex = SLIDE_TEXT_CEX)
}

# One row of the keys below the panels: a title and swatches that are spaced by
# the widths of their labels.
draw_key_row <- function(y, title, labels, colours, border) {
  cap_height <- strheight("X", cex = AXIS_TEXT_CEX)
  text(0, y, title, adj = c(0, 0.5), cex = AXIS_TEXT_CEX)

  x <- 0.19
  for (k in seq_along(labels)) {
    rect(x, y - 0.6 * cap_height, x + 0.022, y + 0.6 * cap_height, col = colours[k], border = border)
    text(x + 0.03, y, labels[k], adj = c(0, 0.5), cex = AXIS_TEXT_CEX)
    x <- x + 0.03 + strwidth(labels[k], cex = AXIS_TEXT_CEX) + 0.035
  }
}

correlation_df <- read.csv(source_data_path("fig11_spatial_correlations_by_class.csv"), stringsAsFactors = FALSE)
scene_dates    <- sort(unique(as.Date(correlation_df$date)))
scene_seasons  <- season_of(scene_dates)

ync_matrix <- to_matrix(correlation_df[correlation_df$region == "YNC", ], names(CLASS_LABELS), scene_dates)
cia_matrix <- to_matrix(correlation_df[correlation_df$region == "CIA", ], c("rainfed", "irrigated"), scene_dates)

draw_figure <- function() {
  layout(matrix(seq_len(3), nrow = 3), heights = c(1, 1.36, 0.36))
  par(las = 1, cex = 1, cex.axis = AXIS_TEXT_CEX, mgp = c(2.6, 0.7, 0))
  # One metric query keeps centred text in place (see set_base_style()).
  invisible(strheight("X", units = "inches"))

  par(mar = c(0.5, 4.2, 2.3, 0.4))
  draw_panel(ync_matrix, scene_seasons, "(a) YNC", show_dates = FALSE)
  par(mar = c(6.4, 4.2, 2.3, 0.4))
  draw_panel(cia_matrix, scene_seasons, "(b) CIA", show_dates = TRUE)

  # Keys of the cropland classes and of the shaded seasons.
  par(mar = c(0, 4.2, 0, 0.4))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  draw_key_row(0.74, "Cropland class", CLASS_LABELS, CLASS_COLOURS, BOX_COLOUR)
  draw_key_row(0.26, "Austral season", SEASON_LABELS, SEASON_COLOURS, "grey70")
}

save_png(
  "fig11_spatial_correlation_by_class.png",
  width  = DEVICE_WIDTH,
  height = DEVICE_HEIGHT,
  res    = DEVICE_RES,
  draw   = draw_figure
)
