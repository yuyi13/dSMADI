#!/usr/bin/env Rscript
# Script: figA1_northern_site_context.R
# Objective: Draw Fig. A1: true-colour images of the regions around the three Northern Hemisphere sites and of the 5 x 5 km subsets that Fig. 18 shows, with the flux towers.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-08-25
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/figA1_sites.csv, figA1_region_true_colour_<site>.tif, figA1_subset_true_colour_<site>.tif
# Outputs: scripts/figures/outputs/figA1_northern_site_context.png
# Usage: Rscript scripts/figures/figA1_northern_site_context.R
# Dependencies: R package terra

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "composite_utils.R"))

# ----------------------------------------------------------------------------
# Settings
# ----------------------------------------------------------------------------

# Size of the published figure: the original drawing at 2000 pixels for 18
# inches, without its blank margins. Text sizes refer to 10 points, and
# TEXT_SCALE is the factor that the 3 x 3 layout of the original applied.
FIGURE_SIZE <- c(1976, 1338)
RESOLUTION  <- 2000 / 18
POINT_SIZE  <- 10
TEXT_SCALE  <- 0.66

# Square panels in pixels from the top-left corner. The region images have 544
# x 544 cells, one per pixel.
PANEL_CENTRE <- c(398, 1033, 1668)
REGION_TOP   <- 44
REGION_SIZE  <- 544
SUBSET_TOP   <- 659
SUBSET_SIZE  <- 534

# Side length of the subsets in metres.
SUBSET_SIDE_M <- 5000

WINDOW_COLOUR <- NEJM_COLOURS[["blue"]]
FRAME_COLOUR  <- "#222222"
DEGREE        <- "\u00B0"
TIMES         <- "\u00D7"

# ----------------------------------------------------------------------------
# Positions
# ----------------------------------------------------------------------------

# Change between longitude and latitude and the UTM zone of a site.
to_utm <- function(longitude, latitude, site) {
  terra::project(cbind(longitude, latitude), from = "EPSG:4326", to = paste0("EPSG:", site$utm_epsg))
}

to_lonlat <- function(easting, northing, site) {
  terra::project(cbind(easting, northing), from = paste0("EPSG:", site$utm_epsg), to = "EPSG:4326")
}

# Limits of the subset of a site in UTM coordinates.
subset_limits <- function(site) {
  half <- SUBSET_SIDE_M / 2
  list(
    x = site$window_easting_m + c(-half, half),
    y = site$window_northing_m + c(-half, half)
  )
}

# Corners of the subset in longitude and latitude: south-west, south-east,
# north-east, north-west. The outline is slightly turned against the axes.
subset_corners <- function(site) {
  limits <- subset_limits(site)
  to_lonlat(limits$x[c(1, 2, 2, 1)], limits$y[c(1, 1, 2, 2)], site)
}

# ----------------------------------------------------------------------------
# Panels
# ----------------------------------------------------------------------------

# Open a square panel with the given limits in user coordinates.
open_panel <- function(centre, top, size, x_limits, y_limits) {
  open_box(c(centre - size / 2, centre + size / 2, top, top + size), FIGURE_SIZE, TEXT_SCALE)
  par(mgp = c(4, 1.4, 0), tcl = -0.35)
  plot.new()
  plot.window(xlim = x_limits, ylim = y_limits, xaxs = "i", yaxs = "i")
}

# Fill the open panel with a true-colour image.
draw_true_colour <- function(file_name) {
  colours <- level_colours(terra::rast(source_data_path(file_name)))
  limits  <- par("usr")
  rasterImage(colours, limits[1], limits[3], limits[2], limits[4], interpolate = FALSE)
}

# Flux tower: a black triangle with a white rim.
draw_tower <- function(position) {
  points(position, pch = 24, cex = 3.5, lwd = 2.8, col = "white", bg = "black")
  points(position, pch = 24, cex = 2.96, lwd = 0.8, col = "black", bg = "black")
}

# Axes with three ticks, title and frame. The lowest latitude has no label.
finish_panel <- function(x_ticks, y_ticks, x_labels, y_labels, title, title_line) {
  axis(1, at = x_ticks, labels = x_labels, cex.axis = 2.4, lwd = 1.4)
  axis(2, at = y_ticks, labels = c("", y_labels[-1]), las = 2, cex.axis = 2.4, lwd = 1.4)
  title(main = title, line = title_line, cex.main = 3.6)
  box(col = FRAME_COLOUR, lwd = 1.4)
}

# Upper panel: the region of 1 x 1 degree with the outline of the subset.
draw_region <- function(site, centre, letter) {
  x_ticks <- seq(site$min_lon, site$max_lon, length.out = 3)
  y_ticks <- seq(site$min_lat, site$max_lat, length.out = 3)
  corners <- subset_corners(site)

  open_panel(centre, REGION_TOP, REGION_SIZE, range(x_ticks), range(y_ticks))
  draw_true_colour(paste0("figA1_region_true_colour_", site$site_id, ".tif"))
  polygon(corners, border = "white", lwd = 5.2)
  polygon(corners, border = WINDOW_COLOUR, lwd = 2.8)
  draw_tower(cbind(site$tower_lon, site$tower_lat))
  finish_panel(
    x_ticks, y_ticks, sprintf("%.1f", x_ticks), sprintf("%.1f", y_ticks),
    title      = sprintf("(%s) %s (%d)", letter, site$site_id, site$year),
    title_line = 1.25
  )
}

# Lower panel: the subset in UTM coordinates. The labels give the longitudes
# along its lower edge and the latitudes along its left edge.
draw_subset <- function(site, centre, letter) {
  limits  <- subset_limits(site)
  x_ticks <- seq(limits$x[1], limits$x[2], length.out = 3)
  y_ticks <- seq(limits$y[1], limits$y[2], length.out = 3)
  tower   <- to_utm(site$tower_lon, site$tower_lat, site)

  open_panel(centre, SUBSET_TOP, SUBSET_SIZE, limits$x, limits$y)
  draw_true_colour(paste0("figA1_subset_true_colour_", site$site_id, ".tif"))

  # Only the tower of CN-Dmn stands inside its subset.
  if (abs(tower[1] - mean(limits$x)) <= SUBSET_SIDE_M / 2 && abs(tower[2] - mean(limits$y)) <= SUBSET_SIDE_M / 2) {
    draw_tower(tower)
  }
  finish_panel(
    x_ticks, y_ticks,
    sprintf("%.2f", to_lonlat(x_ticks, rep(limits$y[1], 3), site)[, 1]),
    sprintf("%.2f", to_lonlat(rep(limits$x[1], 3), y_ticks, site)[, 2]),
    title      = sprintf("(%s) %s (5 %s 5 km)", letter, site$site_id, TIMES),
    title_line = 0.85
  )
  mtext(paste0("Longitude (", DEGREE, "E)"), side = 1, line = 4.1, cex = 2)
}

# ----------------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------------

# Dashed lines from the lower corners of the outline in the region to the
# upper corners of the subset panel below, in pixels.
draw_connectors <- function(site, centre) {
  corners <- subset_corners(site)[1:2, ]
  x_from  <- centre + (corners[, 1] - mean(c(site$min_lon, site$max_lon))) / (site$max_lon - site$min_lon) * REGION_SIZE
  y_from  <- REGION_TOP + (site$max_lat - corners[, 2]) / (site$max_lat - site$min_lat) * REGION_SIZE
  x_to    <- centre + c(-0.5, 0.5) * SUBSET_SIZE
  segments(x_from, y_from, x_to, SUBSET_TOP, col = "white", lwd = 4.2)
  segments(x_from, y_from, x_to, SUBSET_TOP, col = WINDOW_COLOUR, lwd = 1.8, lty = 2)
}

# Connectors, latitude titles and key on top of the panels.
draw_annotations <- function(sites) {
  open_overlay(FIGURE_SIZE)

  for (k in seq_len(nrow(sites))) {
    draw_connectors(sites[k, ], PANEL_CENTRE[k])
  }
  text(
    18, c(REGION_TOP + REGION_SIZE / 2, SUBSET_TOP + SUBSET_SIZE / 2),
    labels = paste0("Latitude (", DEGREE, "N)"),
    srt    = 90,
    cex    = 2
  )

  points(530, 1307, pch = 24, cex = 4.8 * TEXT_SCALE, lwd = 1.8, bg = "black")
  rect(1007, 1285, 1083, 1329, border = WINDOW_COLOUR, lwd = 4.8)
  text(
    c(633, 1147), 1307,
    labels = c("Flux tower", paste("Selected 5", TIMES, "5 km subset")),
    adj    = c(0, 0.5),
    cex    = 3.6 * TEXT_SCALE
  )
}

sites <- utils::read.csv(source_data_path("figA1_sites.csv"), stringsAsFactors = FALSE)

draw_figure <- function() {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  for (k in seq_len(nrow(sites))) {
    draw_region(sites[k, ], PANEL_CENTRE[k], letters[k])
    draw_subset(sites[k, ], PANEL_CENTRE[k], letters[k + 3])
  }
  draw_annotations(sites)
}

save_png(
  "figA1_northern_site_context.png",
  width     = FIGURE_SIZE[1],
  height    = FIGURE_SIZE[2],
  draw      = draw_figure,
  pointsize = POINT_SIZE,
  res       = RESOLUTION
)
