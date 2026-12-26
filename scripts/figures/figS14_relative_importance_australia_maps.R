#!/usr/bin/env Rscript
# Script: figS14_relative_importance_australia_maps.R
# Objective: Reproduce Fig. S14: maps of the relative importance of rSMCI, rTCI and VCI_lag and their histograms for Australia and the wheat-sheep zone.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-08-17
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig14_relative_importance.tif, figS14_histograms.csv, figS14_medians.csv; outlines in ancillary/
# Outputs: scripts/figures/outputs/figS14_relative_importance_australia_maps.png
# Usage: Rscript scripts/figures/figS14_relative_importance_australia_maps.R
# Dependencies: R packages terra, viridisLite
# Plotting adapted from the original analysis code: fig_s8_relaimpo_taylor_aus_weekly_5km.R (processing archive).

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "australia_map_utils.R"))

# Strips for the column titles, the row labels and the colour bar in units of
# one pixel of the original PNG file (72 dpi). The figure is written with two
# pixels per unit.
LEFT_STRIP      <- 32
TOP_STRIP       <- 31
BOTTOM_STRIP    <- 95
PIXELS_PER_UNIT <- 2

# Text sizes relative to the base size set by layout(): the panel text of the
# original code and the text of the strips.
PANEL_TEXT_CEX <- 2.5
STRIP_TEXT_CEX <- 3.17

# Margins in lines: those of the panel frames and histograms, and those that
# terra::plot() used for the maps inside the frames.
PANEL_LINES <- c(2, 2.5, 0.5, 0.5)
MAP_LINES   <- rep(2.1, 4)

COMPONENTS       <- c("rSMCI", "rTCI", "VCI_lag")
COMPONENT_LABELS <- expression(rSMCI, rTCI, VCI[lag])
IMPORTANCE_ZLIM  <- c(0, 0.8)
REGION_COLOURS   <- adjustcolor(NEJM_COLOURS[c("red", "blue")], alpha.f = 0.6)

# Round the medians of the three components to two decimals and change that of
# rTCI so that the three sum to 1.00, as the original code did.
round_medians <- function(medians) {
  rounded    <- round(medians, 2)
  rounded[2] <- round(rounded[2] + 1 - sum(rounded), 2)
  rounded
}

# Panels a to c: map of one component. Values above 0.8 are drawn as 0.8;
# values below 0, which occur in a few cells, stay blank.
draw_map_panel <- function(component_layer, panel_letter, median_aus, median_wsz) {
  par(mar = MAP_LINES)
  open_map_panel()
  draw_layer(
    terra::clamp(component_layer, upper = IMPORTANCE_ZLIM[2]),
    zlim = IMPORTANCE_ZLIM,
    col  = viridisLite::viridis(N_COLOURS),
    add  = TRUE
  )
  draw_outlines(coastline, wheat_sheep_zone, coast_lwd = 0.8, zone_lwd = 1.5)

  par(mar = PANEL_LINES)
  box(lwd = 0.8)

  legend("topleft", legend = paste0("(", panel_letter, ")"), bty = "n", cex = PANEL_TEXT_CEX)
  legend(
    "bottomleft",
    legend = c(sprintf("AUS median = %.2f", median_aus), sprintf("WSZ median = %.2f", median_wsz)),
    bty    = "n",
    cex    = PANEL_TEXT_CEX
  )
}

# Panels d to f: histograms of one component for both regions.
draw_histogram_panel <- function(component, panel_letter) {
  counts <- histograms[histograms$component == component, ]
  plot(
    as_histogram(counts[counts$region == "AUS", ]),
    freq     = TRUE,
    col      = REGION_COLOURS[1],
    border   = "black",
    main     = "",
    xlab     = "",
    ylab     = "",
    xlim     = IMPORTANCE_ZLIM,
    ylim     = c(0, 6e4),
    cex.axis = 2
  )
  plot(as_histogram(counts[counts$region == "WSZ", ]), freq = TRUE, add = TRUE, col = REGION_COLOURS[2], border = "black")

  legend("topleft", legend = paste0("(", panel_letter, ")"), bty = "n", cex = PANEL_TEXT_CEX)
  legend("topright", legend = c("AUS", "WSZ"), fill = REGION_COLOURS, border = "black", bty = "n", cex = PANEL_TEXT_CEX)
}

# Strips: column titles, row labels, axis titles and colour bar, which were
# added in PowerPoint, at their published positions.
draw_strips <- function() {
  open_strip(3 * PANEL_WIDTH, TOP_STRIP)
  text(c(211, 650, 1090), c(13, 13, 16), labels = COMPONENT_LABELS, cex = STRIP_TEXT_CEX)

  open_strip(LEFT_STRIP, 2 * PANEL_HEIGHT)
  text(13, c(191, 605), labels = c("Spatial distribution", "Number of pixels"), srt = 90, cex = STRIP_TEXT_CEX)

  open_strip(3 * PANEL_WIDTH, BOTTOM_STRIP)
  text(c(218, 654, 1096), 24, labels = "Relative importance", cex = STRIP_TEXT_CEX)
  draw_colour_bar(
    c(375, 930), c(49, 62),
    colours     = viridisLite::viridis(N_COLOURS),
    zlim        = IMPORTANCE_ZLIM,
    ticks       = seq(0, 0.8, by = 0.2),
    labels      = sprintf("%.1f", seq(0, 0.8, by = 0.2)),
    cex         = STRIP_TEXT_CEX,
    tick_length = 7,
    label_gap   = 22
  )
}

importance       <- terra::rast(source_data_path("fig14_relative_importance.tif"))
histograms       <- read.csv(source_data_path("figS14_histograms.csv"), stringsAsFactors = FALSE)
medians          <- read.csv(source_data_path("figS14_medians.csv"), stringsAsFactors = FALSE)
coastline        <- read_australian_coastline()
wheat_sheep_zone <- read_wheat_sheep_zone()

draw_figure <- function() {
  layout(
    rbind(c(0, 1, 1, 1), c(2, 4, 6, 8), c(2, 5, 7, 9), c(0, 3, 3, 3)),
    widths  = c(LEFT_STRIP, rep(PANEL_WIDTH, 3)),
    heights = c(TOP_STRIP, PANEL_HEIGHT, PANEL_HEIGHT, BOTTOM_STRIP)
  )
  draw_strips()

  medians_aus <- round_medians(medians$median_aus)
  medians_wsz <- round_medians(medians$median_wsz)
  par(mar = PANEL_LINES)
  for (index in seq_along(COMPONENTS)) {
    draw_map_panel(importance[[COMPONENTS[index]]], letters[index], medians_aus[index], medians_wsz[index])
    draw_histogram_panel(COMPONENTS[index], letters[index + 3])
  }
}

save_png(
  "figS14_relative_importance_australia_maps.png",
  width  = PIXELS_PER_UNIT * (LEFT_STRIP + 3 * PANEL_WIDTH),
  height = PIXELS_PER_UNIT * (TOP_STRIP + 2 * PANEL_HEIGHT + BOTTOM_STRIP),
  res    = PIXELS_PER_UNIT * 72,
  draw   = draw_figure
)
