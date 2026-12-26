#!/usr/bin/env Rscript
# Script: global_helpers.R
# Objective: Provide shared configuration, paths-file, site, raster-grid, date, and inventory helpers for the R steps.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-06-20
# Last updated: 2026-12-25
# Inputs: workflow_config.yaml, the paths file (config/paths.yaml or the file named by DSMADI_PATHS), the site table, GeoTIFF files, and tables.
# Outputs: Validated R objects and CSV inventories.
# Usage: source(file.path(workflow_root, "functions", "global_helpers.R"))
# Dependencies: R packages yaml and terra

# Every stage writes below one of the three output roots, so they must be set. The other
# entries of the paths file belong to single Python steps, which check them.
OUTPUT_ROOT_KEYS <- c("scratch_root", "result_root", "figure_root")

# Return the file named by DSMADI_PATHS, or config/paths.yaml in the workflow folder.
locate_paths_file <- function(workflow_root) {
  example_path <- file.path(workflow_root, "config", "paths.example.yaml")
  default_path <- file.path(workflow_root, "config", "paths.yaml")
  named_path   <- Sys.getenv("DSMADI_PATHS")
  if (nzchar(named_path)) {
    if (!file.exists(named_path)) {
      stop("DSMADI_PATHS names a file that does not exist: ", named_path)
    }
    return(named_path)
  }
  if (!file.exists(default_path)) {
    stop(
      "No paths file found. Copy ", example_path, " to ", default_path,
      " and fill it in, or name a paths file in the environment variable DSMADI_PATHS."
    )
  }
  default_path
}

# Read the paths file and check the storage roots and the Earth Engine project.
load_paths <- function(path) {
  content <- yaml::read_yaml(path)
  paths   <- content$paths
  project <- content$earth_engine$project
  if (!is.list(paths)) {
    stop("Paths file lacks the block 'paths': ", path)
  }
  if (is.null(project) || !nzchar(project)) {
    stop("Paths file lacks earth_engine.project: ", path)
  }
  is_set <- vapply(OUTPUT_ROOT_KEYS, function(key) {
    !is.null(paths[[key]]) && nzchar(paths[[key]])
  }, logical(1))
  if (!all(is_set)) {
    stop("Paths file lacks ", paste(OUTPUT_ROOT_KEYS[!is_set], collapse = ", "), ": ", path)
  }
  for (key in OUTPUT_ROOT_KEYS) {
    if (startsWith(paths[[key]], "/path/to/")) {
      stop("paths.", key, " still holds the placeholder ", paths[[key]], ": ", path)
    }
    if (!grepl("^(/|[A-Za-z]:)", paths[[key]])) {
      stop("paths.", key, " must be an absolute path, found ", paths[[key]], ": ", path)
    }
  }
  list(paths = paths, project = project)
}

# Read workflow_config.yaml and add the site table and the user's paths, as load_config()
# does in global_common.py.
read_workflow_config <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("The yaml package is required to read workflow_config.yaml.")
  }
  workflow_root <- dirname(normalizePath(path))
  config        <- yaml::read_yaml(path)
  local         <- load_paths(locate_paths_file(workflow_root))
  config$paths                <- local$paths
  # The table is named relative to the workflow folder; an absolute path works as well.
  config$paths$site_table     <- if (grepl("^(/|[A-Za-z]:)", config$site_table)) {
    config$site_table
  } else {
    file.path(workflow_root, config$site_table)
  }
  config$earth_engine$project <- local$project
  config
}

# Read the site table and check its columns. Step 1.1 checks the values.
read_sites <- function(path) {
  sites    <- utils::read.csv(path, stringsAsFactors = FALSE)
  required <- c(
    "site_id", "site_name", "lat", "lon", "min_lon", "min_lat", "max_lon", "max_lat",
    "utc_offset_hours"
  )
  missing  <- setdiff(required, names(sites))
  if (length(missing) > 0) {
    stop(sprintf("Site table lacks: %s", paste(missing, collapse = ", ")))
  }
  sites
}

# Return the single row of one site.
site_row <- function(site_df, site_id) {
  selected <- site_df[site_df$site_id == site_id, , drop = FALSE]
  if (nrow(selected) != 1) {
    stop(sprintf("Expected one site row for %s; found %d.", site_id, nrow(selected)))
  }
  selected
}

# Folder of the evaluation tables of all sites, or of one site.
evaluation_folder <- function(config, ndvi_source, site_id = NULL) {
  root <- file.path(config$paths$result_root, "evaluation", ndvi_source)
  if (is.null(site_id)) {
    return(root)
  }
  file.path(root, site_id)
}

# Describe the exact EPSG:4326 grid of one site at one resolution.
target_grid <- function(site, resolution) {
  width  <- round((site$max_lon - site$min_lon) / resolution)
  height <- round((site$max_lat - site$min_lat) / resolution)
  list(
    crs        = "EPSG:4326",
    resolution = resolution,
    width      = width,
    height     = height,
    extent     = c(site$min_lon, site$max_lon, site$min_lat, site$max_lat)
  )
}

# Stop when a raster does not lie on the expected grid of the site.
validate_raster_grid <- function(rst, site, resolution, tolerance = 1e-9) {
  if (!inherits(rst, "SpatRaster")) {
    stop("validate_raster_grid() requires a terra SpatRaster.")
  }
  expected        <- target_grid(site, resolution)
  actual_extent   <- as.vector(terra::ext(rst))
  expected_extent <- expected$extent
  valid <- terra::ncol(rst) == expected$width &&
    terra::nrow(rst) == expected$height &&
    all(abs(terra::res(rst) - resolution) <= tolerance) &&
    all(abs(actual_extent - expected_extent) <= tolerance) &&
    terra::same.crs(rst, expected$crs)
  if (!valid) {
    stop(sprintf(
      "Raster does not match the %.6f-degree grid for %s.",
      resolution,
      site$site_id
    ))
  }
  invisible(TRUE)
}

# Read the value of the first band at one point.
extract_raster_point <- function(rst, longitude, latitude) {
  if (!inherits(rst, "SpatRaster")) {
    stop("extract_raster_point() requires a terra SpatRaster.")
  }
  if (
    length(longitude) != 1 ||
    length(latitude) != 1 ||
    !is.finite(longitude) ||
    !is.finite(latitude)
  ) {
    stop("Point longitude and latitude must each be one finite number.")
  }
  extracted <- terra::extract(
    rst[[1]],
    matrix(c(longitude, latitude), nrow = 1, ncol = 2)
  )
  if (nrow(extracted) != 1 || ncol(extracted) < 1) {
    return(NA_real_)
  }
  as.numeric(extracted[[ncol(extracted)]][[1]])
}

# Read the first date (YYYYMMDD or YYYY-MM-DD) in a file name.
date_from_path <- function(path) {
  match <- regmatches(basename(path), regexpr("[0-9]{4}-?[0-9]{2}-?[0-9]{2}", basename(path)))
  if (length(match) == 0 || is.na(match) || match == "") {
    return(as.Date(NA))
  }
  as.Date(gsub("-", "", match), format = "%Y%m%d")
}

# Read the dates of several file names.
dates_from_paths <- function(paths) {
  as.Date(vapply(paths, function(path) as.character(date_from_path(path)), character(1)))
}

# Write inventory rows, given as a data frame or a list of rows, to a CSV file.
write_inventory <- function(rows, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (is.list(rows) && !is.data.frame(rows)) {
    rows <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  }
  utils::write.csv(rows, path, row.names = FALSE, na = "")
}

# Read --name value pairs; --overwrite is the only option without a value.
parse_cli_args <- function(arguments, defaults = list()) {
  result <- defaults
  index  <- 1
  while (index <= length(arguments)) {
    argument <- arguments[[index]]
    if (!startsWith(argument, "--")) {
      stop(sprintf("Unexpected argument: %s", argument))
    }
    key <- gsub("-", "_", substring(argument, 3))
    if (key == "overwrite") {
      result[[key]] <- TRUE
      index         <- index + 1
    } else {
      if (index == length(arguments)) {
        stop(sprintf("Missing value for %s.", argument))
      }
      result[[key]] <- arguments[[index + 1]]
      index         <- index + 2
    }
  }
  result
}

# Median of the finite values, or NA when there are none.
finite_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  stats::median(x)
}
