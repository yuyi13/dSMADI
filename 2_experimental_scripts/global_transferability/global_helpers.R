#!/usr/bin/env Rscript
# Script: global_helpers.R
# Objective: Provide shared configuration, raster-grid, date, fusion-pair, metric, and inventory helpers.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-06-20
# Last updated: 2026-08-25
# Inputs: Workflow YAML, normalized site CSV, GeoTIFF files, and tabular data.
# Outputs: Validated R objects and CSV inventories.
# Usage: source("/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/global_helpers.R")
# Dependencies: R packages yaml and terra

read_workflow_config <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("The yaml package is required to read workflow_config.yaml.")
  }
  yaml::read_yaml(path)
}

read_sites <- function(path) {
  sites <- utils::read.csv(path, stringsAsFactors = FALSE)
  required <- c(
    "site_id", "site_name", "location_lat", "location_long",
    "bbox_min_lon", "bbox_min_lat", "bbox_max_lon", "bbox_max_lat"
  )
  missing <- setdiff(required, names(sites))
  if (length(missing) > 0) {
    stop(sprintf("Site table lacks: %s", paste(missing, collapse = ", ")))
  }
  sites
}

site_row <- function(site_df, site_id) {
  selected <- site_df[site_df$site_id == site_id, , drop = FALSE]
  if (nrow(selected) != 1) {
    stop(sprintf("Expected one site row for %s; found %d.", site_id, nrow(selected)))
  }
  selected
}

target_grid <- function(site, resolution) {
  width  <- round((site$bbox_max_lon - site$bbox_min_lon) / resolution)
  height <- round((site$bbox_max_lat - site$bbox_min_lat) / resolution)
  list(
    crs        = "EPSG:4326",
    resolution = resolution,
    width      = width,
    height     = height,
    extent     = c(
      site$bbox_min_lon, site$bbox_max_lon,
      site$bbox_min_lat, site$bbox_max_lat
    )
  )
}

validate_raster_grid <- function(rst, site, resolution, tolerance = 1e-9) {
  if (!inherits(rst, "SpatRaster")) {
    stop("validate_raster_grid() requires a terra SpatRaster.")
  }
  expected <- target_grid(site, resolution)
  actual_extent <- as.vector(terra::ext(rst))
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

valid_fraction <- function(rst) {
  counts <- terra::global(!is.na(rst[[1]]), "sum", na.rm = TRUE)[1, 1]
  as.numeric(counts) / terra::ncell(rst[[1]])
}

date_from_path <- function(path) {
  match <- regmatches(basename(path), regexpr("[0-9]{4}-?[0-9]{2}-?[0-9]{2}", basename(path)))
  if (length(match) == 0 || is.na(match) || match == "") {
    return(as.Date(NA))
  }
  as.Date(gsub("-", "", match), format = "%Y%m%d")
}

dates_from_paths <- function(paths) {
  as.Date(vapply(paths, function(path) as.character(date_from_path(path)), character(1)))
}

select_fusion_pairs <- function(fine_files, coarse_files, min_fraction = 0.66) {
  fine_df <- data.frame(
    date          = dates_from_paths(fine_files),
    fine_path     = fine_files,
    fine_fraction = vapply(
      fine_files,
      function(path) valid_fraction(terra::rast(path)),
      numeric(1)
    ),
    stringsAsFactors = FALSE
  )
  coarse_df <- data.frame(
    date        = dates_from_paths(coarse_files),
    coarse_path = coarse_files,
    stringsAsFactors = FALSE
  )
  pairs <- merge(fine_df, coarse_df, by = "date")
  pairs <- pairs[
    !is.na(pairs$date) & pairs$fine_fraction >= min_fraction,
    ,
    drop = FALSE
  ]
  if (nrow(pairs) == 0) {
    return(pairs)
  }
  pairs <- pairs[order(pairs$date, -pairs$fine_fraction), , drop = FALSE]
  pairs <- pairs[!duplicated(pairs$date), , drop = FALSE]
  rownames(pairs) <- NULL
  pairs
}

fusion_pair_for_date <- function(pair_df, target_date) {
  target_date <- as.Date(target_date)
  before <- pair_df[pair_df$date <= target_date, , drop = FALSE]
  after  <- pair_df[pair_df$date >= target_date, , drop = FALSE]
  if (nrow(before) == 0 || nrow(after) == 0) {
    return(NULL)
  }
  first  <- before[which.max(before$date), , drop = FALSE]
  second <- after[which.min(after$date), , drop = FALSE]
  if (first$date == second$date) {
    return(NULL)
  }
  list(first = first, second = second)
}

write_inventory <- function(rows, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (is.list(rows) && !is.data.frame(rows)) {
    rows <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  }
  utils::write.csv(rows, path, row.names = FALSE, na = "")
}

parse_cli_args <- function(arguments, defaults = list()) {
  result <- defaults
  index <- 1
  while (index <= length(arguments)) {
    argument <- arguments[[index]]
    if (!startsWith(argument, "--")) {
      stop(sprintf("Unexpected argument: %s", argument))
    }
    key <- gsub("-", "_", substring(argument, 3))
    if (key == "overwrite") {
      result[[key]] <- TRUE
      index <- index + 1
    } else {
      if (index == length(arguments)) {
        stop(sprintf("Missing value for %s.", argument))
      }
      result[[key]] <- arguments[[index + 1]]
      index <- index + 2
    }
  }
  result
}

safe_correlation <- function(x, y) {
  keep <- stats::complete.cases(x, y)
  if (sum(keep) < 2 || stats::sd(x[keep]) == 0 || stats::sd(y[keep]) == 0) {
    return(NA_real_)
  }
  stats::cor(x[keep], y[keep])
}

finite_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  stats::median(x)
}
