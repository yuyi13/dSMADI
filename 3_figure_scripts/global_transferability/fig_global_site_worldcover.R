#!/usr/bin/env Rscript
# Script: fig_global_site_worldcover.R
# Objective: Plot the 12 Australian and three global transferability sites over ESA WorldCover land cover.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-07-23
# Last updated: 2026-08-25
# Inputs: Australian and site-level ESA WorldCover rasters plus repository AU/global site metadata CSVs.
# Outputs: global_site_worldcover_zoom.png in figures/global_transferability.
# Usage: /apps/R/4.5.0/bin/Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/global_transferability/fig_global_site_worldcover.R
# Dependencies: R package terra; Arial font.

library(terra)

PROJECT_ROOT <- "/g/data/ym05/agri_drought"
REPO_ROOT    <- "/g/data/ym05/github/yuyi13/dSMADI"

australia_site_path <- file.path(
  REPO_ROOT,
  "0_ancillary",
  "au",
  "0_study_sites.csv"
)
global_site_path <- file.path(
  REPO_ROOT,
  "2_experimental_scripts",
  "global_transferability",
  "config",
  "sites_normalized.csv"
)
australia_worldcover_path <- file.path(
  "/g/data/yx97/EO_collections/ESA/WorldCover",
  "ESA_WorldCover_100m_v200.tif"
)
global_worldcover_dir <- file.path(
  PROJECT_ROOT,
  "global_transferability",
  "reference",
  "esa_worldcover_2021"
)
output_dir <- file.path(
  PROJECT_ROOT,
  "figures",
  "global_transferability"
)
png_path <- file.path(output_dir, "global_site_worldcover_zoom.png")

global_site_order <- c("US-Mo3", "CH-Oe2", "CN-Dmn")

colours <- c(
  "#006400",
  "#FFBB22",
  "#FFFF4C",
  "#F096FF",
  "#FA0000",
  "#B4B4B4",
  "#F0F0F0",
  "#0064C8",
  "#0096A0",
  "#00CF75",
  "#FAE6A0"
)
colours_alpha <- adjustcolor(colours, alpha.f = 0.8)
lc_breaks <- c(0, 11, 21, 31, 41, 51, 61, 71, 81, 91, 96, 101)
australia_site_df <- read.csv(
  australia_site_path,
  stringsAsFactors = FALSE,
  check.names      = FALSE
)
required_australia_columns <- c(
  "siteid", "lat", "lon", "xmn", "xmx", "ymn", "ymx"
)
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
australia_site_df$display_id <- paste0("AU-", australia_site_df$siteid)

global_site_df <- read.csv(
  global_site_path,
  stringsAsFactors = FALSE,
  check.names      = FALSE
)
required_global_columns <- c(
  "site_id", "lat", "lon", "min_lon", "min_lat", "max_lon", "max_lat"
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
global_order_index <- match(global_site_order, global_site_df$site_id)
if (anyNA(global_order_index)) {
  stop(
    "Global site table must contain: ",
    paste(global_site_order, collapse = ", ")
  )
}
global_site_df <- global_site_df[global_order_index, , drop = FALSE]

global_worldcover_paths <- file.path(
  global_worldcover_dir,
  paste0(
    "worldcover_v200_2021_",
    global_site_df$site_id,
    "_0p001.tif"
  )
)
required_files <- c(
  australia_site_path,
  global_site_path,
  australia_worldcover_path,
  global_worldcover_paths
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop(
    "Required input file(s) not found:\n",
    paste0("  - ", missing_files, collapse = "\n")
  )
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

australia_worldcover <- rast(australia_worldcover_path)
global_worldcover <- lapply(global_worldcover_paths, rast)

draw_worldcover_image <- function(site_worldcover) {
  raster_matrix <- as.matrix(site_worldcover, wide = TRUE)
  longitude_centres <- xFromCol(
    site_worldcover,
    seq_len(ncol(site_worldcover))
  )
  latitude_centres <- yFromRow(
    site_worldcover,
    nrow(site_worldcover):1L
  )
  plot_matrix <- t(
    raster_matrix[nrow(raster_matrix):1L, , drop = FALSE]
  )

  image(
    x         = longitude_centres,
    y         = latitude_centres,
    z         = plot_matrix,
    col       = colours_alpha,
    breaks    = lc_breaks,
    xlab      = NA,
    ylab      = NA,
    xaxs      = "i",
    yaxs      = "i",
    cex.axis  = 2.2,
    useRaster = TRUE
  )
}

draw_australia_panel <- function(panel_index) {
  site_worldcover <- crop(
    australia_worldcover,
    ext(
      australia_site_df$xmn[panel_index],
      australia_site_df$xmx[panel_index],
      australia_site_df$ymn[panel_index],
      australia_site_df$ymx[panel_index]
    )
  )

  draw_worldcover_image(site_worldcover)
  title(
    paste0(
      "(",
      letters[panel_index],
      ") ",
      australia_site_df$display_id[panel_index]
    ),
    cex.main = 3
  )
  points(
    australia_site_df$lon[panel_index],
    australia_site_df$lat[panel_index],
    pch = 17,
    col = "black",
    cex = 6
  )
}

draw_global_panel <- function(site_index) {
  panel_index <- 12L + site_index
  draw_worldcover_image(global_worldcover[[site_index]])
  title(
    paste0(
      "(",
      letters[panel_index],
      ") ",
      global_site_df$site_id[site_index]
    ),
    cex.main = 3
  )
  points(
    global_site_df$lon[site_index],
    global_site_df$lat[site_index],
    pch = 17,
    col = "black",
    cex = 6
  )
}

render_figure <- function() {
  layout_matrix <- rbind(
    c(1L, 2L, 3L, 4L),
    c(5L, 6L, 7L, 8L),
    c(9L, 10L, 11L, 12L),
    c(0L, 13L, 14L, 15L)
  )
  layout(layout_matrix)
  par(
    family = "Arial",
    mar    = c(2.5, 4, 4, 2),
    mgp    = c(3, 1.6, 0)
  )

  for (panel_index in seq_len(nrow(australia_site_df))) {
    message(australia_site_df$display_id[panel_index])
    draw_australia_panel(panel_index)
  }
  for (site_index in seq_along(global_worldcover)) {
    message(global_site_df$site_id[site_index])
    draw_global_panel(site_index)
  }
}

message("Writing ", png_path)
png(
  filename = png_path,
  width    = 1500,
  height   = 1600
)
render_figure()
dev.off()

message("Finished combined ESA WorldCover site figure.")
