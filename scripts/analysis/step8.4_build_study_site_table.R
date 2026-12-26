#!/usr/bin/env Rscript
# Script: step8.4_build_study_site_table.R
# Objective: Join the 12 Australian and three northern study sites in one table and add their Köppen–Geiger climate classes.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-07-24
# Last updated: 2026-12-25
# Inputs: ancillary/study_sites.csv, ancillary/northern_site_metadata.csv, pipeline/global/config/sites.csv, and the 1991–2020 Köppen–Geiger raster of Beck et al. (2023), https://doi.org/10.6084/m9.figshare.21789074.
# Outputs: ancillary/all_study_sites.csv
# Usage: Rscript scripts/analysis/step8.4_build_study_site_table.R <Köppen–Geiger raster> [output file]
# Dependencies: R package terra

library(terra)

# Folder of the repository. R writes a space in the path of the script as ~+~.
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
repo_root   <- dirname(dirname(dirname(normalizePath(script_file))))

# The climate raster and, optionally, another output file.
arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) < 1L) {
  stop("Name the Köppen–Geiger raster as the first argument.")
}

WGS84_CRS <- "EPSG:4326"

# Codes of the raster values 1 to 30.
KG_CODES <- c(
  "Af", "Am", "Aw",
  "BWh", "BWk", "BSh", "BSk",
  "Csa", "Csb", "Csc", "Cwa", "Cwb", "Cwc", "Cfa", "Cfb", "Cfc",
  "Dsa", "Dsb", "Dsc", "Dsd", "Dwa", "Dwb", "Dwc", "Dwd",
  "Dfa", "Dfb", "Dfc", "Dfd",
  "ET", "EF"
)

# Order of the northern sites in the output table.
GLOBAL_SITE_ORDER <- c("US-Mo3", "CH-Oe2", "CN-Dmn")

australia_site_path <- file.path(repo_root, "ancillary", "study_sites.csv")
global_site_path    <- file.path(repo_root, "pipeline", "global", "config", "sites.csv")
global_landsat_path <- file.path(repo_root, "ancillary", "northern_site_metadata.csv")
kg_path             <- arguments[1]
output_path         <- if (length(arguments) > 1L) {
  arguments[2]
} else {
  file.path(repo_root, "ancillary", "all_study_sites.csv")
}

# Stop before any reading when an input is missing.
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

# Read the site tables and check their columns.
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

# The Landsat tile of a northern site is the tile of its representative Landsat 9 image. The
# path and row of the scenes that the global pipeline uses are in its site table.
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

# Bring both tables to the same columns.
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

# Read the climate class at each site.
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
