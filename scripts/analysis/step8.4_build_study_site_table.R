#!/usr/bin/env Rscript
# Script: create_all_study_sites_csv.R
# Objective: Harmonize the 12 Australian and three global study sites and sample their Köppen–Geiger climate classes.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2026-07-24
# Last updated: 2026-08-25
# Inputs: Repository AU/global site CSVs and the external Beck et al. (2023) 1991–2020 Köppen–Geiger GeoTIFF.
# Outputs: 2_experimental_scripts/global_transferability/config/all_study_sites.csv.
# Usage: /apps/R/4.5.0/bin/Rscript /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/create_all_study_sites_csv.R
# Dependencies: R package terra.

library(terra)

PROJECT_ROOT <- "/g/data/ym05/agri_drought"
REPO_ROOT    <- "/g/data/ym05/github/yuyi13/dSMADI"
WGS84_CRS    <- "EPSG:4326"

KG_CODES <- c(
  "Af", "Am", "Aw",
  "BWh", "BWk", "BSh", "BSk",
  "Csa", "Csb", "Csc", "Cwa", "Cwb", "Cwc", "Cfa", "Cfb", "Cfc",
  "Dsa", "Dsb", "Dsc", "Dsd", "Dwa", "Dwb", "Dwc", "Dwd",
  "Dfa", "Dfb", "Dfc", "Dfd",
  "ET", "EF"
)
GLOBAL_SITE_ORDER <- c("US-Mo3", "CH-Oe2", "CN-Dmn")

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
global_landsat_path <- file.path(
  REPO_ROOT,
  "2_experimental_scripts",
  "global_transferability",
  "landsat9_ndvi_final_three_sites_metadata.csv"
)
kg_path <- file.path(
  PROJECT_ROOT,
  "global_transferability",
  "reference",
  "koppen_geiger",
  "1991_2020",
  "koppen_geiger_0p1.tif"
)
output_path <- file.path(
  REPO_ROOT,
  "2_experimental_scripts",
  "global_transferability",
  "config",
  "all_study_sites.csv"
)

required_files <- c(
  australia_site_path,
  global_site_path,
  global_landsat_path,
  kg_path
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop(
    "Required input file(s) not found:\n",
    paste0("  - ", missing_files, collapse = "\n")
  )
}

australia_site_df <- read.csv(
  australia_site_path,
  stringsAsFactors = FALSE,
  check.names      = FALSE
)
required_australia_columns <- c(
  "sitename", "siteid", "lat", "lon", "timezone", "standard_timezone",
  "landcover", "landsat_tile.s.", "xmn", "xmx", "ymn", "ymx"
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

global_site_df <- read.csv(
  global_site_path,
  stringsAsFactors = FALSE,
  check.names      = FALSE
)
required_global_columns <- c(
  "site_id", "site_name", "lat", "lon",
  "min_lon", "min_lat", "max_lon", "max_lat"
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
global_order_index <- match(GLOBAL_SITE_ORDER, global_site_df$site_id)
if (anyNA(global_order_index)) {
  stop(
    "Global site table must contain: ",
    paste(GLOBAL_SITE_ORDER, collapse = ", ")
  )
}
global_site_df <- global_site_df[global_order_index, , drop = FALSE]

global_landsat_df <- read.csv(
  global_landsat_path,
  stringsAsFactors = FALSE,
  check.names      = FALSE
)
required_landsat_columns <- c(
  "site_id", "representative_landsat9_image_id"
)
missing_landsat_columns <- setdiff(
  required_landsat_columns,
  names(global_landsat_df)
)
if (length(missing_landsat_columns) > 0L) {
  stop(
    "Missing global Landsat metadata column(s): ",
    paste(missing_landsat_columns, collapse = ", ")
  )
}
landsat_order_index <- match(
  global_site_df$site_id,
  global_landsat_df$site_id
)
if (anyNA(landsat_order_index)) {
  stop("Global Landsat metadata does not cover every global site.")
}
global_landsat_df <- global_landsat_df[
  landsat_order_index,
  ,
  drop = FALSE
]
global_landsat_tiles <- sub(
  "^.*/LC09_([0-9]{3})([0-9]{3})_.*$",
  "\\1_\\2",
  global_landsat_df$representative_landsat9_image_id
)
if (any(!grepl("^[0-9]{3}_[0-9]{3}$", global_landsat_tiles))) {
  stop("Could not parse a Landsat path/row for every global site.")
}

# These regional zones mirror the original table's conversion from civil time
# to a fixed standard-time zone without daylight-saving transitions.
global_timezones <- data.frame(
  siteid = GLOBAL_SITE_ORDER,
  timezone = c(
    "America/Chicago",
    "Europe/Zurich",
    "Asia/Shanghai"
  ),
  standard_timezone = c(
    "America/Regina",
    "Africa/Lagos",
    "Asia/Shanghai"
  ),
  stringsAsFactors = FALSE
)

australia_output <- data.frame(
  sitename          = australia_site_df$sitename,
  siteid            = paste0("AU-", australia_site_df$siteid),
  lat               = australia_site_df$lat,
  lon               = australia_site_df$lon,
  timezone          = australia_site_df$timezone,
  standard_timezone = australia_site_df$standard_timezone,
  climate           = NA_character_,
  landcover         = australia_site_df$landcover,
  landsat_tile.s.   = australia_site_df$landsat_tile.s.,
  xmn               = australia_site_df$xmn,
  xmx               = australia_site_df$xmx,
  ymn               = australia_site_df$ymn,
  ymx               = australia_site_df$ymx,
  check.names       = FALSE
)

global_output <- data.frame(
  sitename          = global_site_df$site_name,
  siteid            = global_site_df$site_id,
  lat               = global_site_df$lat,
  lon               = global_site_df$lon,
  timezone          = global_timezones$timezone,
  standard_timezone = global_timezones$standard_timezone,
  climate           = NA_character_,
  landcover         = rep("vege", nrow(global_site_df)),
  landsat_tile.s.   = global_landsat_tiles,
  xmn               = global_site_df$min_lon,
  xmx               = global_site_df$max_lon,
  ymn               = global_site_df$min_lat,
  ymx               = global_site_df$max_lat,
  check.names       = FALSE
)

all_site_df <- rbind(australia_output, global_output)
if (
  nrow(all_site_df) != 15L ||
  anyDuplicated(all_site_df$siteid) > 0L
) {
  stop("The harmonized table must contain 15 uniquely identified sites.")
}

kg_raster <- rast(kg_path)
if (!is.lonlat(kg_raster)) {
  stop("The Köppen–Geiger raster must use a longitude/latitude CRS.")
}
site_points <- vect(
  all_site_df,
  geom = c("lon", "lat"),
  crs  = WGS84_CRS
)
kg_values <- extract(
  kg_raster,
  site_points,
  ID = FALSE
)[, 1]
if (
  anyNA(kg_values) ||
  any(kg_values < 1L | kg_values > length(KG_CODES)) ||
  any(kg_values != as.integer(kg_values))
) {
  stop("A sampled Köppen–Geiger value is missing or outside the 1–30 classes.")
}
all_site_df$climate <- KG_CODES[as.integer(kg_values)]

dir.create(
  dirname(output_path),
  recursive    = TRUE,
  showWarnings = FALSE
)
write.csv(
  all_site_df,
  output_path,
  row.names = FALSE,
  na        = ""
)

message(
  "Wrote ",
  nrow(all_site_df),
  " sites with sampled Köppen–Geiger classes to ",
  output_path
)
