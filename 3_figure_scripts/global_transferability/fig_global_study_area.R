#!/usr/bin/env Rscript
# Script: fig_global_study_area.R
# Objective: Map the Australian study area and 15 study sites over present-day Köppen–Geiger climate classes.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-07-23
# Last updated: 2026-08-25
# Inputs: Beck et al. (2023) 1991–2020 Köppen–Geiger GeoTIFF, Natural Earth land polygons, and Australian/global site CSVs.
# Outputs: Separate Robinson map and Köppen–Geiger legend PNG/PDF files in figures/global_transferability.
# Usage: /apps/R/4.5.0/bin/Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/global_transferability/fig_global_study_area.R
# Dependencies: R package terra; PROJ support for ESRI:54030; Arial font.

library(terra)

PROJECT_ROOT   <- "/g/data/ym05/agri_drought"
REPO_ROOT      <- "/g/data/ym05/github/yuyi13/dSMADI"
ROBINSON_CRS   <- "ESRI:54030"
WGS84_CRS      <- "EPSG:4326"
MAP_LAT_MIN    <- -60
MAP_LAT_MAX    <- 85
# This remains highly visible at 300 dpi without hiding the clustered Australian sites.
SITE_POINT_CEX <- 1.5

kg_path <- file.path(
  PROJECT_ROOT,
  "global_transferability",
  "reference",
  "koppen_geiger",
  "1991_2020",
  "koppen_geiger_0p1.tif"
)
world_path <- file.path(
  PROJECT_ROOT,
  "global_transferability",
  "reference",
  "natural_earth",
  "ne_110m_admin_0_countries.shp"
)
global_site_path <- file.path(
  REPO_ROOT,
  "2_experimental_scripts",
  "global_transferability",
  "config",
  "sites_normalized.csv"
)
australia_site_path <- file.path(
  REPO_ROOT,
  "0_ancillary",
  "au",
  "0_study_sites.csv"
)
output_dir <- file.path(
  PROJECT_ROOT,
  "figures",
  "global_transferability"
)
png_path <- file.path(output_dir, "global_study_area_robinson.png")
pdf_path <- file.path(output_dir, "global_study_area_robinson.pdf")
legend_png_path <- file.path(output_dir, "koppen_geiger_legend.png")
legend_pdf_path <- file.path(output_dir, "koppen_geiger_legend.pdf")

required_files <- c(
  kg_path,
  world_path,
  global_site_path,
  australia_site_path
)
missing_files  <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop(
    "Required input file(s) not found:\n",
    paste0("  - ", missing_files, collapse = "\n")
  )
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

kg_codes <- c(
  "Af", "Am", "Aw",
  "BWh", "BWk", "BSh", "BSk",
  "Csa", "Csb", "Csc", "Cwa", "Cwb", "Cwc", "Cfa", "Cfb", "Cfc",
  "Dsa", "Dsb", "Dsc", "Dsd", "Dwa", "Dwb", "Dwc", "Dwd",
  "Dfa", "Dfb", "Dfc", "Dfd",
  "ET", "EF"
)
kg_rgb <- rbind(
  c(0, 0, 255),
  c(0, 120, 255),
  c(70, 170, 250),
  c(255, 0, 0),
  c(255, 150, 150),
  c(245, 165, 0),
  c(255, 220, 100),
  c(255, 255, 0),
  c(200, 200, 0),
  c(150, 150, 0),
  c(150, 255, 150),
  c(100, 200, 100),
  c(50, 150, 50),
  c(200, 255, 80),
  c(100, 255, 80),
  c(50, 200, 0),
  c(255, 0, 255),
  c(200, 0, 200),
  c(150, 50, 150),
  c(150, 100, 150),
  c(170, 175, 255),
  c(90, 120, 220),
  c(75, 80, 180),
  c(50, 0, 135),
  c(0, 255, 255),
  c(55, 200, 255),
  c(0, 125, 125),
  c(0, 70, 95),
  c(178, 178, 178),
  c(102, 102, 102)
)
kg_colours <- rgb(
  red   = kg_rgb[, 1],
  green = kg_rgb[, 2],
  blue  = kg_rgb[, 3],
  maxColorValue = 255
)
kg_plot_colours <- adjustcolor(kg_colours, alpha.f = 0.60)

make_line <- function(longitude, latitude) {
  vect(
    cbind(longitude, latitude),
    type = "lines",
    crs  = WGS84_CRS
  )
}

make_world_frame <- function() {
  edge_lon <- seq(-179.999, 179.999, length.out = 721L)
  edge_lat <- seq(MAP_LAT_MIN, MAP_LAT_MAX, length.out = 291L)

  frame_coordinates <- rbind(
    cbind(
      longitude = rep(-179.999, length(edge_lat)),
      latitude  = edge_lat
    ),
    cbind(
      longitude = edge_lon[-1L],
      latitude  = rep(MAP_LAT_MAX, length(edge_lon) - 1L)
    ),
    cbind(
      longitude = rep(179.999, length(edge_lat) - 1L),
      latitude  = rev(edge_lat[-length(edge_lat)])
    ),
    cbind(
      longitude = rev(edge_lon[-c(1L, length(edge_lon))]),
      latitude  = rep(MAP_LAT_MIN, length(edge_lon) - 2L)
    ),
    c(-179.999, MAP_LAT_MIN)
  )

  vect(
    frame_coordinates,
    type = "polygons",
    crs  = WGS84_CRS
  )
}

make_graticule <- function() {
  parallel_latitudes <- c(-60, -30, 0, 30, 60)
  meridian_longitudes <- c(-120, -60, 0, 60, 120)
  dense_longitudes <- seq(-179.999, 179.999, by = 0.5)
  dense_latitudes  <- seq(MAP_LAT_MIN, MAP_LAT_MAX, by = 0.5)

  parallels <- lapply(parallel_latitudes, function(latitude) {
    make_line(
      longitude = dense_longitudes,
      latitude  = rep(latitude, length(dense_longitudes))
    )
  })
  meridians <- lapply(meridian_longitudes, function(longitude) {
    make_line(
      longitude = rep(longitude, length(dense_latitudes)),
      latitude  = dense_latitudes
    )
  })

  Reduce(rbind, c(parallels, meridians))
}

make_bound <- function(x_min, x_max, y_min, y_max) {
  edge_longitudes <- seq(x_min, x_max, length.out = 101L)
  edge_latitudes  <- seq(y_min, y_max, length.out = 101L)
  bound_coordinates <- rbind(
    cbind(edge_longitudes, rep(y_min, length(edge_longitudes))),
    cbind(rep(x_max, length(edge_latitudes) - 1L), edge_latitudes[-1L]),
    cbind(
      rev(edge_longitudes[-length(edge_longitudes)]),
      rep(y_max, length(edge_longitudes) - 1L)
    ),
    cbind(
      rep(x_min, length(edge_latitudes) - 2L),
      rev(edge_latitudes[-c(1L, length(edge_latitudes))])
    ),
    c(x_min, y_min)
  )

  vect(
    bound_coordinates,
    type = "polygons",
    crs  = WGS84_CRS
  )
}

project_points <- function(longitude, latitude) {
  points_wgs84 <- vect(
    data.frame(
      longitude = longitude,
      latitude  = latitude
    ),
    geom = c("longitude", "latitude"),
    crs  = WGS84_CRS
  )
  crds(project(points_wgs84, ROBINSON_CRS))
}

format_longitude <- function(longitude) {
  if (longitude == 0) {
    return("0°")
  }
  paste0(abs(longitude), "°", ifelse(longitude < 0, "W", "E"))
}

format_latitude <- function(latitude) {
  if (latitude == 0) {
    return("0°")
  }
  paste0(abs(latitude), "°", ifelse(latitude < 0, "S", "N"))
}

kg_raster <- rast(kg_path)
if (!is.lonlat(kg_raster)) {
  stop("The Köppen–Geiger raster must use a longitude/latitude CRS.")
}
kg_minmax <- global(
  kg_raster,
  fun    = c("min", "max"),
  na.rm  = TRUE
)
if (kg_minmax$min[1] < 1 || kg_minmax$max[1] > length(kg_codes)) {
  stop("Unexpected Köppen–Geiger class value outside the supported 1–30 range.")
}

global_site_df <- read.csv(
  global_site_path,
  stringsAsFactors = FALSE,
  check.names      = FALSE
)
required_global_columns <- c(
  "site_id", "lat", "lon"
)
missing_global_columns <- setdiff(
  required_global_columns,
  names(global_site_df)
)
if (length(missing_global_columns) > 0L) {
  stop(
    "Missing global site-table column(s): ",
    paste(missing_global_columns, collapse = ", ")
  )
}
if (nrow(global_site_df) != 3L) {
  stop("Expected exactly three global transferability sites.")
}

australia_site_df <- read.csv(
  australia_site_path,
  stringsAsFactors = FALSE,
  check.names      = FALSE
)
required_australia_columns <- c("siteid", "lat", "lon")
missing_australia_columns <- setdiff(
  required_australia_columns,
  names(australia_site_df)
)
if (length(missing_australia_columns) > 0L) {
  stop(
    "Missing Australian site-table column(s): ",
    paste(missing_australia_columns, collapse = ", ")
  )
}
if (nrow(australia_site_df) != 12L) {
  stop("Expected exactly 12 Australian study sites.")
}

world_wgs84 <- makeValid(vect(world_path))
coastline_wgs84 <- aggregate(world_wgs84)
all_site_df <- rbind(
  data.frame(
    lon = australia_site_df$lon,
    lat = australia_site_df$lat
  ),
  data.frame(
    lon = global_site_df$lon,
    lat = global_site_df$lat
  )
)

message("Projecting map layers to Robinson (", ROBINSON_CRS, ")...")
display_extent <- ext(-180, 180, MAP_LAT_MIN, MAP_LAT_MAX)
kg_robinson <- project(
  crop(kg_raster, display_extent),
  ROBINSON_CRS,
  method = "near",
  res    = 20000,
  mask   = TRUE
)
coastline_robinson <- project(
  crop(coastline_wgs84, display_extent),
  ROBINSON_CRS
)
frame_robinson     <- project(make_world_frame(), ROBINSON_CRS)
graticule_robinson <- project(make_graticule(), ROBINSON_CRS)
australia_bound_robinson <- project(
  make_bound(112, 154, -45, -10),
  ROBINSON_CRS
)
site_points_robinson <- project(
  vect(
    all_site_df,
    geom = c("lon", "lat"),
    crs  = WGS84_CRS
  ),
  ROBINSON_CRS
)
frame_extent <- ext(frame_robinson)
frame_width  <- xmax(frame_extent) - xmin(frame_extent)
frame_height <- ymax(frame_extent) - ymin(frame_extent)
map_xlim <- c(
  xmin(frame_extent) - 0.015 * frame_width,
  xmax(frame_extent) + 0.050 * frame_width
)
map_ylim <- c(
  ymin(frame_extent) - 0.080 * frame_height,
  ymax(frame_extent) + 0.010 * frame_height
)

draw_map_panel <- function() {
  par(
    family = "Arial",
    mar    = c(0.1, 0.2, 0.2, 0.2),
    mgp    = c(3, 2, 0),
    xaxs   = "i",
    yaxs   = "i"
  )

  plot.new()
  plot.window(
    xlim = map_xlim,
    ylim = map_ylim,
    asp  = 1,
    xaxs = "i",
    yaxs = "i"
  )
  plot(
    frame_robinson,
    add    = TRUE,
    col    = "white",
    border = NA
  )
  plot(
    kg_robinson,
    add     = TRUE,
    col     = kg_plot_colours,
    breaks  = seq(0.5, length(kg_codes) + 0.5, by = 1),
    legend  = FALSE,
    axes    = FALSE,
    colNA   = NA,
    maxcell = Inf
  )
  plot(
    graticule_robinson,
    add = TRUE,
    col = adjustcolor("#4A4A4A", alpha.f = 0.42),
    lwd = 0.65
  )
  plot(
    coastline_robinson,
    add    = TRUE,
    col    = NA,
    border = adjustcolor("#666666", alpha.f = 0.80),
    lwd    = 1.05
  )
  plot(
    australia_bound_robinson,
    add    = TRUE,
    col    = NA,
    border = "#111111",
    lwd    = 2.4
  )

  site_xy <- crds(site_points_robinson)
  points(
    x   = site_xy[, 1],
    y   = site_xy[, 2],
    pch = 17,
    col = "black",
    cex = SITE_POINT_CEX
  )

  parallel_latitudes <- c(-60, -30, 0, 30, 60)
  latitude_label_xy <- project_points(
    longitude = rep(179.5, length(parallel_latitudes)),
    latitude  = parallel_latitudes
  )
  text(
    x      = latitude_label_xy[, 1],
    y      = latitude_label_xy[, 2],
    labels = vapply(parallel_latitudes, format_latitude, character(1)),
    pos    = 4,
    offset = 1.20,
    cex    = 1.26,
    col    = "#333333",
    xpd    = NA
  )

  meridian_longitudes <- c(-120, -60, 0, 60, 120)
  longitude_label_xy <- project_points(
    longitude = meridian_longitudes,
    latitude  = rep(MAP_LAT_MIN, length(meridian_longitudes))
  )
  text(
    x      = longitude_label_xy[, 1],
    y      = longitude_label_xy[, 2],
    labels = vapply(meridian_longitudes, format_longitude, character(1)),
    pos    = 1,
    offset = 1.00,
    cex    = 1.26,
    col    = "#333333",
    xpd    = NA
  )

  plot(
    frame_robinson,
    add    = TRUE,
    col    = NA,
    border = "#888888",
    lwd    = 1.2
  )

}

draw_legend_panel <- function() {
  par(
    family = "Arial",
    mar    = c(0.1, 0.1, 0.1, 0.1),
    xaxs   = "i",
    yaxs   = "i"
  )
  plot.new()
  legend(
    "center",
    legend    = kg_codes,
    fill      = kg_plot_colours,
    title     = "Köppen–Geiger climate class",
    ncol      = 3,
    cex       = 1.25,
    x.intersp = 0.70,
    y.intersp = 0.85,
    bty       = "n"
  )
}

render_map_figure <- function() {
  draw_map_panel()
}

render_legend_figure <- function() {
  draw_legend_panel()
}

message("Writing ", png_path)
png(
  filename = png_path,
  width    = 3400,
  height   = 1520,
  units    = "px",
  res      = 300,
  type     = "cairo",
  bg       = "white"
)
render_map_figure()
dev.off()

message("Writing ", pdf_path)
cairo_pdf(
  filename = pdf_path,
  width    = 12,
  height   = 5.36,
  family   = "Arial",
  bg       = "white"
)
render_map_figure()
dev.off()

message("Writing ", legend_png_path)
png(
  filename = legend_png_path,
  width    = 900,
  height   = 760,
  units    = "px",
  res      = 300,
  type     = "cairo",
  bg       = "transparent"
)
render_legend_figure()
dev.off()

message("Writing ", legend_pdf_path)
cairo_pdf(
  filename = legend_pdf_path,
  width    = 3.00,
  height   = 2.53,
  family   = "Arial",
  bg       = "transparent"
)
render_legend_figure()
dev.off()

message("Finished global study-area and legend figures.")
