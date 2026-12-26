#!/usr/bin/env Rscript
# Script: fig01_study_area.R
# Objective: Draw Fig. 1: land cover of the Australian study area (A), the 15 one-degree tiles around the flux towers (a-o) and the global Koeppen-Geiger climate zones with the 15 sites (B).
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-09
# Last updated: 2026-12-22
# Inputs: scripts/figures/source_data/fig01_sites.csv, fig01_australia_land_cover.tif, fig01_tile_land_cover.tif, fig01_climate_zones.tif, fig01_world_land.geojson; ancillary/australia_coastline.geojson, ancillary/wheat_sheep_zone.geojson
# Outputs: scripts/figures/outputs/fig01_study_area.png
# Usage: Rscript scripts/figures/fig01_study_area.R
# Dependencies: R package terra (with PROJ support for the Robinson projection)

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))
source(file.path(get_script_dir(), "composite_utils.R"))

# ----------------------------------------------------------------------------
# Geometry, in pixels from the top-left corner of the figure
# ----------------------------------------------------------------------------

FIGURE_SIZE <- c(2352, 1602)

# The three parts were drawn separately and assembled in PowerPoint. Each part
# has its own text scale: the cex values of the original code apply inside a
# part once this base value is set.
MAP_A_BOX      <- c(left = 86.6, right = 856.4, top = 31, bottom = 754)
MAP_A_CEX      <- 1.083
MAP_B_BOX      <- c(left = 367.6, right = 1224.6, top = 1208.3, bottom = 1589.6)
MAP_B_CEX      <- 1.058
ZONE_KEY_BOX   <- c(left = 0, right = 459, top = 1213, bottom = 1600)
ZONE_KEY_CEX   <- 2.126
TILE_GRID_LEFT <- 862
TILE_GRID_TOP  <- -8
TILE_WIDTH     <- 375
TILE_HEIGHT    <- 400
TILE_CEX       <- 0.66

# Margins of a tile in lines of text (bottom, left, top, right), and the
# height of a line at the text scale of the tiles.
TILE_MARGIN <- c(2.5, 4, 4, 2)
TILE_LINE   <- 14.4 * TILE_CEX

# Text heights of the labels added in PowerPoint, as cex of the 12-pixel base
# size: panel letters and axis titles, land-cover key, its title, A and B.
LABEL_CEX     <- 34.3 / 12
COVER_KEY_CEX <- 37.2 / 12
HEADING_CEX   <- 44.3 / 12
PART_CEX      <- 59 / 12

# Degree sign, written as an escape so that the script runs in every locale.
DEGREE <- "\u00B0"

# Tile letters on map A and site letters on map B (left end, middle height).
SITE_LETTERS <- data.frame(
  letter = letters[1:15],
  x      = c(726, 588, 812, 583, 105, 193, 758, 783, 749, 656, 643, 707, 597, 808, 997),
  y      = c(622, 494, 520, 618, 457, 499, 376, 569, 723, 539, 637, 507, 1302, 1268, 1296)
)

# ----------------------------------------------------------------------------
# Colours and classes
# ----------------------------------------------------------------------------

# ESA WorldCover classes with the colours of the product at 80% opacity. The
# breaks put one class code into each interval. Class 70 (snow and ice) and
# class 100 (moss and lichen) occur in a few cells only and have no key.
LAND_COVER <- data.frame(
  code   = c(10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 100),
  name   = c(
    "Tree cover", "Shrubland", "Grassland", "Cropland", "Built-up", "Sparse vegetation",
    "Snow and ice", "Water bodies", "Herbaceous wetland", "Mangroves", "Moss and lichen"
  ),
  colour = grDevices::adjustcolor(
    c(
      "#006400", "#FFBB22", "#FFFF4C", "#F096FF", "#FA0000", "#B4B4B4",
      "#F0F0F0", "#0064C8", "#0096A0", "#00CF75", "#FAE6A0"
    ),
    alpha.f = 0.8
  )
)
LAND_COVER_BREAKS <- c(0, 11, 21, 31, 41, 51, 61, 71, 81, 91, 96, 101)

# Koeppen-Geiger zones 1 to 30 with the colours of Beck et al. (2023) at 60%
# opacity.
CLIMATE_ZONES <- data.frame(
  name   = c(
    "Af", "Am", "Aw", "BWh", "BWk", "BSh", "BSk", "Csa", "Csb", "Csc", "Cwa", "Cwb", "Cwc", "Cfa", "Cfb",
    "Cfc", "Dsa", "Dsb", "Dsc", "Dsd", "Dwa", "Dwb", "Dwc", "Dwd", "Dfa", "Dfb", "Dfc", "Dfd", "ET", "EF"
  ),
  colour = grDevices::adjustcolor(
    c(
      "#0000FF", "#0078FF", "#46AAFA", "#FF0000", "#FF9696", "#F5A500", "#FFDC64", "#FFFF00", "#C8C800", "#969600",
      "#96FF96", "#64C864", "#329632", "#C8FF50", "#64FF50", "#32C800", "#FF00FF", "#C800C8", "#963296", "#966496",
      "#AAAFFF", "#5A78DC", "#4B50B4", "#320087", "#00FFFF", "#37C8FF", "#007D7D", "#00465F", "#B2B2B2", "#666666"
    ),
    alpha.f = 0.6
  )
)

# ----------------------------------------------------------------------------
# Drawing functions
# ----------------------------------------------------------------------------

# Draw land-cover classes between the given bounds, with axes and frame.
draw_land_cover <- function(layer, bounds, cex_axis) {
  classes <- terra::as.matrix(layer, wide = TRUE)
  image(
    x         = bounds$min_lon + (seq_len(ncol(classes)) - 0.5) / ncol(classes) * (bounds$max_lon - bounds$min_lon),
    y         = bounds$min_lat + (seq_len(nrow(classes)) - 0.5) / nrow(classes) * (bounds$max_lat - bounds$min_lat),
    z         = t(classes[rev(seq_len(nrow(classes))), ]),
    col       = LAND_COVER$colour,
    breaks    = LAND_COVER_BREAKS,
    xlab      = NA,
    ylab      = NA,
    cex.axis  = cex_axis,
    useRaster = TRUE
  )
}

# Scale bar of 1000 km in four parts. Its length in degrees holds for the
# middle latitude of the map, and it starts at 5% of the map width and height.
draw_scale_bar <- function() {
  limits <- par("usr")
  width  <- 1000 / (6378.137 * cos(mean(limits[3:4]) * pi / 180)) * 180 / pi
  height <- width / 25
  left   <- limits[1] + 0.05 * diff(limits[1:2])
  bottom <- limits[3] + 0.05 * diff(limits[3:4])
  edges  <- left + seq(0, 1, by = 0.25) * width

  rect(edges[1:4], bottom, edges[2:5], bottom + height, col = c("white", "black", "white", "black"))
  text(edges[c(1, 3, 5)], bottom, labels = c("0", "500", "1000"), adj = c(0.5, -1), cex = 2)
  text(edges[3], bottom, labels = "km", adj = c(0.5, 1), cex = 2)
}

# Map A: land cover, coastline, wheat-sheep zone and the 12 Australian tiles.
draw_map_a <- function(land_cover, sites) {
  open_box(MAP_A_BOX, FIGURE_SIZE, MAP_A_CEX)
  par(mgp = c(3, 1.4, 0))
  draw_land_cover(land_cover, data.frame(min_lon = 112, max_lon = 154, min_lat = -45, max_lat = -10), cex_axis = 2)

  # The bundled coastline also covers the islands north of Australia, which
  # the published map leaves out: keep the parts south of 11 degrees south,
  # and the mainland and the Torres Strait islands south of 10 degrees south.
  coastline <- terra::disagg(read_coastline())
  extents   <- vapply(seq_len(nrow(coastline)), function(k) as.vector(terra::ext(coastline[k])), numeric(4))
  is_south  <- extents[4, ] < -11 & !(extents[1, ] > 150 & extents[4, ] > -12)
  is_strait <- extents[4, ] < -10 & extents[1, ] < 144 & extents[2, ] > 141
  terra::lines(coastline[is_south | is_strait], col = "black", lwd = 2)
  terra::lines(read_wheat_sheep_zone(), col = "red", lwd = 3)

  tiles <- sites[startsWith(sites$site_id, "AU-"), ]
  rect(tiles$min_lon, tiles$min_lat, tiles$max_lon, tiles$max_lat, border = "black", lwd = 5)
  draw_scale_bar()
}

# One tile: land cover, title and the position of the flux tower. The first
# three rows of the grid hold four tiles, the last row the northern three.
draw_tile <- function(layer, site, panel_index) {
  cell   <- ifelse(panel_index <= 12, panel_index, panel_index + 1) - 1
  left   <- TILE_GRID_LEFT + (cell %% 4) * TILE_WIDTH
  top    <- TILE_GRID_TOP + (cell %/% 4) * TILE_HEIGHT
  margin <- TILE_MARGIN * TILE_LINE

  open_box(
    c(
      left   = left + margin[2],
      right  = left + TILE_WIDTH - margin[4],
      top    = top + margin[3],
      bottom = top + TILE_HEIGHT - margin[1]
    ),
    FIGURE_SIZE,
    TILE_CEX
  )
  par(mgp = c(3, 1.6, 0))
  draw_land_cover(layer, site, cex_axis = 2.2)
  points(site$lon, site$lat, pch = 17, col = "black", cex = 6)

  # The title sits in the middle of the top margin.
  text(
    mean(par("usr")[1:2]),
    grconvertY(1 - (top + margin[3] / 2) / FIGURE_SIZE[2], from = "ndc", to = "user"),
    labels = paste0("(", site$panel, ") ", site$site_id),
    cex    = 3,
    font   = 2,
    xpd    = NA
  )
}

# Turn longitudes and latitudes into a line or polygon in the projection of
# map B.
project_shape <- function(longitude, latitude, type) {
  shape <- terra::vect(cbind(longitude, latitude), type = type, crs = "EPSG:4326")
  terra::project(shape, "ESRI:54030")
}

# Points along the edges of a longitude-latitude box, so that the edges
# follow the curved meridians of the projection.
box_outline <- function(min_lon, max_lon, min_lat, max_lat, n = 300) {
  longitudes <- seq(min_lon, max_lon, length.out = n)
  latitudes  <- seq(min_lat, max_lat, length.out = n)
  cbind(
    c(longitudes, rep(max_lon, n), rev(longitudes), rep(min_lon, n)),
    c(rep(min_lat, n), latitudes, rep(max_lat, n), rev(latitudes))
  )
}

# Coordinates of points in the projection of map B.
project_points <- function(longitude, latitude) {
  points_lonlat <- terra::vect(cbind(longitude, latitude), type = "points", crs = "EPSG:4326")
  terra::crds(terra::project(points_lonlat, "ESRI:54030"))
}

# Map B: climate zones in the Robinson projection, with graticule, coastline,
# the bounds of map A and the 15 sites.
draw_map_b <- function(zones, land, sites) {
  frame_edge  <- box_outline(-179.999, 179.999, -60, 85)
  map_frame   <- project_shape(frame_edge[, 1], frame_edge[, 2], "polygons")
  study_edge  <- box_outline(112, 154, -45, -10)
  study_frame <- project_shape(study_edge[, 1], study_edge[, 2], "polygons")
  extent      <- as.vector(terra::ext(map_frame))
  width       <- extent[2] - extent[1]
  height      <- extent[4] - extent[3]

  open_box(MAP_B_BOX, FIGURE_SIZE, MAP_B_CEX)
  plot.new()
  plot.window(
    xlim = c(extent[1] - 0.015 * width, extent[2] + 0.050 * width),
    ylim = c(extent[3] - 0.080 * height, extent[4] + 0.010 * height),
    asp  = 1,
    xaxs = "i",
    yaxs = "i"
  )

  # Each climate zone gets its colour through its number (1 to 30).
  zone_colours <- matrix(CLIMATE_ZONES$colour[terra::as.matrix(zones, wide = TRUE)], nrow = nrow(zones))
  zone_extent  <- as.vector(terra::ext(zones))
  zone_colours[is.na(zone_colours)] <- "transparent"
  rasterImage(zone_colours, zone_extent[1], zone_extent[3], zone_extent[2], zone_extent[4], interpolate = FALSE)

  latitudes       <- c(-60, -30, 0, 30, 60)
  longitudes      <- c(-120, -60, 0, 60, 120)
  graticule_steps <- seq(-179.999, 179.999, by = 0.5)
  for (latitude in latitudes) {
    terra::lines(
      project_shape(graticule_steps, rep(latitude, length(graticule_steps)), "lines"),
      col = grDevices::adjustcolor("#4A4A4A", alpha.f = 0.42),
      lwd = 0.65
    )
  }
  for (longitude in longitudes) {
    terra::lines(
      project_shape(rep(longitude, 291), seq(-60, 85, by = 0.5), "lines"),
      col = grDevices::adjustcolor("#4A4A4A", alpha.f = 0.42),
      lwd = 0.65
    )
  }

  terra::lines(terra::project(land, "ESRI:54030"), col = grDevices::adjustcolor("#666666", alpha.f = 0.80), lwd = 1.05)
  terra::lines(study_frame, col = "#111111", lwd = 2.4)
  points(project_points(sites$lon, sites$lat), pch = 17, col = "black", cex = 1.5)

  text(
    project_points(rep(179.5, 5), latitudes),
    labels = paste0(abs(latitudes), DEGREE, c("S", "S", "", "N", "N")),
    pos    = 4,
    offset = 1.2,
    cex    = 1.26,
    col    = "#333333",
    xpd    = NA
  )
  text(
    project_points(longitudes, rep(-60, 5)),
    labels = paste0(abs(longitudes), DEGREE, c("W", "W", "", "E", "E")),
    pos    = 1,
    offset = 1,
    cex    = 1.26,
    col    = "#333333",
    xpd    = NA
  )
  terra::lines(map_frame, col = "#888888", lwd = 1.2)
}

# Key of the climate zones in three columns.
draw_zone_key <- function() {
  open_box(ZONE_KEY_BOX, FIGURE_SIZE, ZONE_KEY_CEX)
  plot.new()
  legend(
    "center",
    legend    = CLIMATE_ZONES$name,
    fill      = CLIMATE_ZONES$colour,
    title     = "K\u00F6ppen\u2013Geiger climate class",
    ncol      = 3,
    cex       = 1.25,
    x.intersp = 0.70,
    y.intersp = 0.85,
    bty       = "n"
  )
}

# Key of the land-cover classes and the flux towers in two columns.
draw_land_cover_key <- function() {
  key <- LAND_COVER[!LAND_COVER$name %in% c("Snow and ice", "Moss and lichen"), ]
  x   <- c(rep(28, 5), rep(462, 4))
  y   <- c(971, 1015, 1060, 1104, 1149)[c(1:5, 1:4)]

  text(408, 895, labels = "Land cover", cex = HEADING_CEX)
  rect(x, y - 11, x + 27, y + 11, col = key$colour, border = "black")
  text(x + 62, y, labels = key$name, adj = c(0, 0.5), cex = COVER_KEY_CEX)
  points(489, 1149, pch = 17, cex = 3.8)
  text(524, 1149, labels = "FLUXNET", adj = c(0, 0.5), cex = COVER_KEY_CEX)
}

# Labels, keys and frames that were added in PowerPoint.
draw_labels <- function() {
  open_overlay(FIGURE_SIZE)

  text(147, 88, labels = "A", cex = PART_CEX)
  text(1196, 1255, labels = "B", cex = PART_CEX)
  text(478, 806, labels = paste0("Longitude (", DEGREE, "E)"), cex = LABEL_CEX)
  text(17, 394, labels = paste0("Latitude (", DEGREE, "N)"), cex = LABEL_CEX, srt = 90)
  text(SITE_LETTERS$x, SITE_LETTERS$y, labels = paste0("(", SITE_LETTERS$letter, ")"), adj = c(0, 0.5), cex = LABEL_CEX)
  text(883, c(1497, 1538), labels = c("Primary", "study area"), adj = c(0, 0.5), cex = LABEL_CEX)

  rect(149, 585, 182, 610, border = "red", lwd = 4.9)
  text(380, 598, labels = "Wheat-sheep zone", col = "red", cex = LABEL_CEX)
  draw_north_arrow(left = 776, top = 54, height = 125)
  draw_land_cover_key()
  rect(5, 1207, 1235, 1595, lwd = 7.4, lty = "43")
}

sites <- utils::read.csv(source_data_path("fig01_sites.csv"), stringsAsFactors = FALSE)
tiles <- terra::rast(source_data_path("fig01_tile_land_cover.tif"))

draw_figure <- function() {
  par(mar = c(0, 0, 0, 0))
  plot.new()

  for (panel_index in seq_len(nrow(sites))) {
    draw_tile(tiles[[panel_index]], sites[panel_index, ], panel_index)
  }
  draw_map_b(
    terra::rast(source_data_path("fig01_climate_zones.tif")),
    terra::vect(source_data_path("fig01_world_land.geojson")),
    sites
  )
  draw_map_a(terra::rast(source_data_path("fig01_australia_land_cover.tif")), sites)
  draw_zone_key()
  draw_labels()
}

save_png("fig01_study_area.png", width = FIGURE_SIZE[1], height = FIGURE_SIZE[2], draw = draw_figure)
