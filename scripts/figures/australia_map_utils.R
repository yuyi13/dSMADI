#!/usr/bin/env Rscript
# Script: australia_map_utils.R
# Objective: Provide the map panels and panel grids shared by the figures that map the whole of Australia (Figs. 4, 5, 14, S2, S3, S4 and S14).
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: None; the figure scripts pass their own source data, and the outlines come from ancillary/.
# Outputs: Helper functions only; the figures are written by the calling scripts.
# Usage: source(file.path(get_script_dir(), "australia_map_utils.R")) after figure_utils.R
# Dependencies: figure_utils.R; R packages terra, viridisLite
# Plotting adapted from the original analysis code: fig_4_aus_pattern.R, fig_9_multi_ci.R and fig_5_cor_aus.R (processing archive).

# ----------------------------------------------------------------------------
# Panel geometry
# ----------------------------------------------------------------------------

# Panel size in pixels. The original PNG files had panels of 433.3 x 400 pixels
# at 72 dpi; whole pixels are used here, so the original text sizes and line
# widths apply unchanged. The margins (bottom, left, top, right) leave
# 430 x 396 pixels for each map, which is the number of cells per map in the
# source data. Every stored cell is therefore drawn as exactly one pixel.
PANEL_WIDTH   <- 433
PANEL_HEIGHT  <- 400
PANEL_MARGINS <- c(2, 2, 2, 1)

# Number of colours of every map.
N_COLOURS <- 64

# Prepare the next panel for a map; one inch is 72 pixels on the PNG device.
set_panel_margins <- function() {
  par(mai = PANEL_MARGINS / 72)
}

# Read the coastline of Australia alone. The bundled coastline also holds the
# land of neighbouring countries inside the map window. Those parts lie north
# of 10.95 degrees south, or, for the Louisiade Archipelago, east of 150
# degrees east and north of 12 degrees south. The islands of Torres Strait
# (142.0 to 142.5 degrees east) are Australian and are kept.
read_australian_coastline <- function() {
  parts  <- terra::disagg(read_coastline())
  limits <- vapply(seq_len(nrow(parts)), function(part) as.vector(terra::ext(parts[part])), numeric(4))
  west   <- limits[1, ]
  south  <- limits[3, ]

  is_neighbour <- south > -10.95 | (west > 150 & south > -12)
  is_torres    <- west > 142 & west < 142.5 & south > -11
  parts[!is_neighbour | is_torres]
}

# Draw the coastline in black and, where the figure shows it, the outline of
# the wheat-sheep zone in red.
draw_outlines <- function(coastline, zone = NULL, coast_lwd = 1, zone_lwd = 1) {
  terra::lines(coastline, col = "black", lwd = coast_lwd)
  if (!is.null(zone)) {
    terra::lines(zone, col = "red", lwd = zone_lwd)
  }
}

# ----------------------------------------------------------------------------
# Monthly maps (Figs. 4, S2 and S3)
# ----------------------------------------------------------------------------

# Strips for the month titles, the years and the key, in pixels.
MONTHLY_LEFT_STRIP   <- 98
MONTHLY_TOP_STRIP    <- 104
MONTHLY_BOTTOM_STRIP <- 236

# Text size of the strips relative to the base size set by layout()
# (cex = 0.66 for a layout with three or more rows or columns).
MONTHLY_TEXT_CEX <- 12

# Draw the colour bar of the monthly maps with the index name on its left.
# Horizontal positions are pixels from the left edge of the map grid.
draw_monthly_colour_bar <- function(index_label, label_x, bar_x, zlim, ticks, tick_labels) {
  text(label_x, 95, labels = index_label, cex = MONTHLY_TEXT_CEX)
  draw_colour_bar(
    bar_x, c(70, 115),
    colours     = rev(spectral_ramp(N_COLOURS)),
    zlim        = zlim,
    ticks       = ticks,
    labels      = tick_labels,
    cex         = MONTHLY_TEXT_CEX,
    tick_length = 25,
    label_gap   = 76,
    frame_lwd   = 2
  )
}

# Draw the 96 monthly maps, one row per year and one column per month, with
# the reversed Spectral ramp (dry conditions in red). draw_key() draws the
# strip below the maps. The zone is drawn when it is given.
draw_monthly_maps <- function(maps, zlim, draw_key, coastline, zone = NULL) {
  years <- unique(substr(names(maps), 1, 4))

  panel_numbers <- matrix(3 + seq_len(12 * length(years)), nrow = length(years), byrow = TRUE)
  layout(
    rbind(c(0, rep(1, 12)), cbind(2, panel_numbers), c(0, rep(3, 12))),
    widths  = c(MONTHLY_LEFT_STRIP, rep(PANEL_WIDTH, 12)),
    heights = c(MONTHLY_TOP_STRIP, rep(PANEL_HEIGHT, length(years)), MONTHLY_BOTTOM_STRIP)
  )

  open_strip(12 * PANEL_WIDTH, MONTHLY_TOP_STRIP)
  text(PANEL_WIDTH * (seq_len(12) - 0.5), 78, labels = month.abb, adj = c(0.5, 0), cex = MONTHLY_TEXT_CEX)

  open_strip(MONTHLY_LEFT_STRIP, length(years) * PANEL_HEIGHT)
  text(44, PANEL_HEIGHT * (seq_along(years) - 0.5), labels = years, srt = 90, cex = MONTHLY_TEXT_CEX)

  open_strip(12 * PANEL_WIDTH, MONTHLY_BOTTOM_STRIP)
  draw_key()

  for (month in seq_len(terra::nlyr(maps))) {
    set_panel_margins()
    draw_layer(maps[[month]], zlim = zlim, col = rev(spectral_ramp(N_COLOURS)))
    draw_outlines(coastline, zone, zone_lwd = 6)
  }
}

# Write a figure of 96 monthly maps.
save_monthly_maps <- function(file_name, maps, zlim, draw_key, coastline, zone = NULL) {
  save_png(
    file_name,
    width  = MONTHLY_LEFT_STRIP + 12 * PANEL_WIDTH,
    height = MONTHLY_TOP_STRIP + 8 * PANEL_HEIGHT + MONTHLY_BOTTOM_STRIP,
    draw   = function() draw_monthly_maps(maps, zlim, draw_key, coastline, zone)
  )
}

# ----------------------------------------------------------------------------
# Correlation maps (Figs. 5 and S4)
# ----------------------------------------------------------------------------

# Strips for the column titles, the row labels and the key, in pixels.
CORRELATION_LEFT_STRIP   <- 48
CORRELATION_RIGHT_STRIP  <- 8
CORRELATION_TOP_STRIP    <- 46
CORRELATION_BOTTOM_STRIP <- 146

# Text sizes relative to the base size set by layout(): the panel letters and
# medians of the original code and the text of the strips.
LETTER_CEX           <- 4
MEDIAN_CEX           <- 3
CORRELATION_TEXT_CEX <- 4.75

# Draw one correlation map with its letter and the two printed medians.
draw_correlation_panel <- function(layer, zlim, colours, panel_letter, medians, coastline, zone) {
  set_panel_margins()
  draw_layer(layer, zlim = zlim, col = colours)
  draw_outlines(coastline, zone, zone_lwd = 3)

  legend("topleft", legend = paste0("(", panel_letter, ")"), cex = LETTER_CEX, bty = "n")
  legend(
    "bottomleft",
    legend = c(
      paste0("AUS median = ", round(medians$median_aus, 2)),
      paste0("WSZ median = ", round(medians$median_wsz_box, 2))
    ),
    cex    = MEDIAN_CEX,
    bty    = "n"
  )
}

# Draw the strip below the maps: the colour bar of the absolute correlations,
# the symbol of the wheat-sheep zone and the colour bar of the differences.
draw_correlation_key <- function() {
  open_strip(5 * PANEL_WIDTH, CORRELATION_BOTTOM_STRIP)

  # The outer tick labels reach a few pixels beyond the map grid, so clipping
  # is switched off for this strip.
  old_par <- par(xpd = NA)
  on.exit(par(old_par))

  text(440, 40, labels = expression(R[abs]), cex = CORRELATION_TEXT_CEX)
  draw_colour_bar(
    c(11, 844), c(68, 88),
    colours     = viridisLite::viridis(N_COLOURS),
    zlim        = c(0, 1),
    ticks       = seq(0, 1, by = 0.25),
    labels      = c("0.0", "0.25", "0.5", "0.75", "1.0"),
    cex         = CORRELATION_TEXT_CEX,
    tick_length = 10,
    label_gap   = 34
  )

  text(1081, c(32, 78), labels = c("Wheat-sheep zone", "(WSZ)"), col = "red", cex = CORRELATION_TEXT_CEX)
  rect(1055, 104, 1108, 139, border = "red", lwd = 6)

  text(1723, 40, labels = expression(R[diff]), cex = CORRELATION_TEXT_CEX)
  draw_colour_bar(
    c(1309, 2145), c(68, 88),
    colours     = coolwarm_ramp(N_COLOURS),
    zlim        = c(-1, 1),
    ticks       = seq(-1, 1, by = 0.5),
    labels      = sprintf("%.1f", seq(-1, 1, by = 0.5)),
    cex         = CORRELATION_TEXT_CEX,
    tick_length = 10,
    label_gap   = 34
  )
}

# Draw the three rows of correlation maps (SMADI, rSMCI and their difference)
# for the SPEI time scales of 1, 3, 6, 12 and 24 months. The panels are drawn
# row by row, so their letters run from (a) to (o). absolute_maps holds the
# ten maps of the first two rows and difference_maps the five of the last.
draw_correlation_maps <- function(absolute_maps, difference_maps, medians, row_labels, row_label_y) {
  time_scales <- c(1, 3, 6, 12, 24)
  coastline   <- read_australian_coastline()
  zone        <- read_wheat_sheep_zone()

  layout(
    rbind(c(0, rep(1, 5), 0), cbind(2, matrix(4:18, nrow = 3, byrow = TRUE), 0), c(0, rep(3, 5), 0)),
    widths  = c(CORRELATION_LEFT_STRIP, rep(PANEL_WIDTH, 5), CORRELATION_RIGHT_STRIP),
    heights = c(CORRELATION_TOP_STRIP, rep(PANEL_HEIGHT, 3), CORRELATION_BOTTOM_STRIP)
  )

  open_strip(5 * PANEL_WIDTH, CORRELATION_TOP_STRIP)
  text(
    PANEL_WIDTH * (seq_along(time_scales) - 0.5) + 5, 20,
    labels = paste0(time_scales, "-month scale"),
    cex    = CORRELATION_TEXT_CEX
  )

  open_strip(CORRELATION_LEFT_STRIP, 3 * PANEL_HEIGHT)
  text(22, row_label_y, labels = row_labels, srt = 90, cex = CORRELATION_TEXT_CEX)

  draw_correlation_key()

  # Maps, limits and colours of the three rows.
  absolute_row <- list(maps = absolute_maps, zlim = c(0, 1), colours = viridisLite::viridis(N_COLOURS))
  map_rows     <- list(
    SMADI      = absolute_row,
    rSMCI      = absolute_row,
    difference = list(maps = difference_maps, zlim = c(-1, 1), colours = coolwarm_ramp(N_COLOURS))
  )

  panel_number <- 0
  for (row_name in names(map_rows)) {
    map_row <- map_rows[[row_name]]
    for (time_scale in time_scales) {
      panel_number <- panel_number + 1
      layer_name   <- sprintf("%s_%02d", tolower(row_name), time_scale)

      draw_correlation_panel(
        map_row$maps[[layer_name]],
        zlim         = map_row$zlim,
        colours      = map_row$colours,
        panel_letter = letters[panel_number],
        medians      = medians[medians$map == row_name & medians$spei_months == time_scale, ],
        coastline    = coastline,
        zone         = zone
      )
    }
  }
}

# Read the three source data files of a correlation figure and write it.
# figure_name is the prefix of the files, "fig05" or "figS04".
save_correlation_maps <- function(file_name, figure_name, row_labels, row_label_y) {
  absolute_maps   <- terra::rast(source_data_path(paste0(figure_name, "_absolute_correlations.tif")))
  difference_maps <- terra::rast(source_data_path(paste0(figure_name, "_correlation_differences.tif")))
  medians         <- read.csv(source_data_path(paste0(figure_name, "_correlation_medians.csv")))

  save_png(
    file_name,
    width  = CORRELATION_LEFT_STRIP + 5 * PANEL_WIDTH + CORRELATION_RIGHT_STRIP,
    height = CORRELATION_TOP_STRIP + 3 * PANEL_HEIGHT + CORRELATION_BOTTOM_STRIP,
    draw   = function() {
      draw_correlation_maps(absolute_maps, difference_maps, medians, row_labels, row_label_y)
    }
  )
}

# ----------------------------------------------------------------------------
# Relative importance (Figs. 14 and S14)
# ----------------------------------------------------------------------------

# Open a map panel as terra::plot() did in the original code: longitude and
# latitude have the aspect ratio of the central latitude (27.5 degrees south),
# and the map is centred inside the current margins.
open_map_panel <- function() {
  plot.new()
  plot.window(
    xlim = c(112, 154),
    ylim = c(-45, -10),
    asp  = 1 / cos(27.5 * pi / 180),
    xaxs = "i",
    yaxs = "i"
  )
}

# Build a histogram object from the rows of one panel and region in a source
# data table (lower and upper class limits and counts), so that plot() draws
# it exactly as hist() drew the full data.
as_histogram <- function(classes) {
  breaks <- c(classes$lower, classes$upper[nrow(classes)])
  structure(
    list(
      breaks   = breaks,
      counts   = classes$count,
      density  = classes$count / sum(classes$count) / diff(breaks),
      mids     = (classes$lower + classes$upper) / 2,
      xname    = "",
      equidist = TRUE
    ),
    class = "histogram"
  )
}
