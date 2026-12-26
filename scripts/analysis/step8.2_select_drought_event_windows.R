#!/usr/bin/env Rscript
# Script: step8.2_select_drought_event_windows.R
# Objective: Select, near each of three northern-hemisphere cropland towers, the cropland-dominated 5 km window with the best monthly coverage of 100 m dSMADI over a 12-month period, for display.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-08-23
# Last updated: 2026-12-25
# Inputs: Site table of the global pipeline (pipeline/global/config/sites.csv); daily gap-filled MODIS dSMADI GeoTIFFs; ESA WorldCover 2021 rasters.
# Outputs: drought_story_spatial_windows.csv and drought_story_spatial_window_candidates.csv under <store>/global_transferability/evaluation/modis/.
# Usage: Rscript scripts/analysis/step8.2_select_drought_event_windows.R
# Dependencies: R package terra; base R packages stats and utils

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

options(stringsAsFactors = FALSE)

if (!requireNamespace("terra", quietly = TRUE)) {
  stop("The terra package is required.")
}

# Window of 5 km at 100 m, searched up to 2.4 km from the tower in 100 m steps; at least 60 per cent
# cropland (WorldCover class 40) where possible.
NDVI_SOURCE        <- "modis"
CHIP_SIZE_M        <- 5000
CHIP_RES_M         <- 100
MAX_OFFSET_M       <- 2400
SEARCH_STEP_M      <- 100
CROPLAND_CLASS     <- 40
CROPLAND_THRESHOLD <- 0.60

# Site table of this repository, found from the place of this script. R writes a space in the path
# of the script as ~+~.
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
site_path   <- file.path(dirname(script_file), "..", "..", "pipeline", "global", "config", "sites.csv")

# Input and output paths.
index_root <- file.path(
  "/scratch/os22/yy4778/agri_drought/global/indices/highres/gapfilled",
  NDVI_SOURCE
)
worldcover_root <- file.path(
  "/g/data/ym05/agri_drought/global_transferability/reference",
  "esa_worldcover_2021"
)
output_root <- file.path(
  "/g/data/ym05/agri_drought/global_transferability/evaluation",
  NDVI_SOURCE
)
selected_path <- file.path(output_root, "drought_story_spatial_windows.csv")
candidate_path <- file.path(
  output_root,
  "drought_story_spatial_window_candidates.csv"
)

# Sites, 12-month periods and UTM zones.
events <- data.frame(
  site_id     = c("CH-Oe2", "US-Mo3", "CN-Dmn"),
  event_start = as.Date(c("2022-01-01", "2023-01-01", "2021-03-01")),
  event_end   = as.Date(c("2022-12-31", "2023-12-31", "2022-02-28")),
  utm_epsg    = c(32632L, 32615L, 32647L)
)

# Stop when a required file is missing.
assert_file <- function(path) {
  if (!file.exists(path)) {
    stop("Missing required file: ", path)
  }
}

# The 12 months of a period.
month_sequence <- function(event_start) {
  seq.Date(event_start, by = "1 month", length.out = 12L)
}

# Daily dSMADI files of one month.
find_monthly_files <- function(site_id, month_start) {
  root <- file.path(index_root, site_id, "smadi_log")
  pattern <- sprintf("%s[0-9]{2}\\.tif$", format(month_start, "%Y%m"))
  sort(list.files(
    root,
    pattern = pattern,
    recursive = TRUE,
    full.names = TRUE
  ))
}

# The 100 m UTM grid around a tower that holds every candidate window.
make_search_grid <- function(site_row, utm_epsg) {
  tower_wgs84 <- terra::vect(
    data.frame(lon = site_row$lon, lat = site_row$lat),
    geom = c("lon", "lat"),
    crs = "EPSG:4326"
  )
  tower_utm <- terra::project(tower_wgs84, sprintf("EPSG:%d", utm_epsg))
  tower_xy <- terra::crds(tower_utm)[1, ]
  search_half_size <- CHIP_SIZE_M / 2 + MAX_OFFSET_M
  search_size <- search_half_size * 2
  template <- terra::rast(
    ncols = search_size / CHIP_RES_M,
    nrows = search_size / CHIP_RES_M,
    xmin = tower_xy[[1]] - search_half_size,
    xmax = tower_xy[[1]] + search_half_size,
    ymin = tower_xy[[2]] - search_half_size,
    ymax = tower_xy[[2]] + search_half_size,
    crs = sprintf("EPSG:%d", utm_epsg)
  )
  list(template = template, tower_xy = tower_xy)
}

# Pixels with at least one value in a month.
monthly_finite_mask <- function(site_id, month_start, search_template) {
  files <- find_monthly_files(site_id, month_start)
  if (length(files) == 0) {
    return(matrix(
      0,
      nrow = terra::nrow(search_template),
      ncol = terra::ncol(search_template)
    ))
  }
  daily_utm <- terra::project(
    terra::rast(files),
    search_template,
    method = "bilinear",
    threads = TRUE
  )
  finite_mask <- terra::app(
    daily_utm,
    fun = function(values) {
      as.integer(any(is.finite(values)))
    }
  )
  terra::as.matrix(finite_mask, wide = TRUE)
}

# Cumulative sums, so that the sum of any rectangle needs four look-ups.
integral_matrix <- function(values) {
  row_cumulative <- t(apply(values, 1, cumsum))
  cumulative <- apply(row_cumulative, 2, cumsum)
  padded <- matrix(
    0,
    nrow = nrow(values) + 1L,
    ncol = ncol(values) + 1L
  )
  padded[-1, -1] <- cumulative
  padded
}

# Sum within one rectangle.
rectangle_sum <- function(integral, row_start, row_end, col_start, col_end) {
  integral[row_end + 1L, col_end + 1L] -
    integral[row_start, col_end + 1L] -
    integral[row_end + 1L, col_start] +
    integral[row_start, col_start]
}

# Coverage, cropland share and distance from the tower of every candidate window, combined into a
# score.
score_candidates <- function(monthly_masks, crop_mask) {
  monthly_integrals <- lapply(monthly_masks, integral_matrix)
  crop_integral <- integral_matrix(crop_mask)
  offsets <- seq(-MAX_OFFSET_M, MAX_OFFSET_M, by = SEARCH_STEP_M)
  candidates <- expand.grid(
    offset_easting_m = offsets,
    offset_northing_m = offsets,
    KEEP.OUT.ATTRS = FALSE
  )
  cell_count <- (CHIP_SIZE_M / CHIP_RES_M)^2
  monthly_fractions <- matrix(
    NA_real_,
    nrow = nrow(candidates),
    ncol = length(monthly_masks)
  )
  cropland_fraction <- numeric(nrow(candidates))

  for (candidate_index in seq_len(nrow(candidates))) {
    offset_x <- candidates$offset_easting_m[[candidate_index]]
    offset_y <- candidates$offset_northing_m[[candidate_index]]
    col_start <- as.integer(
      round((offset_x + MAX_OFFSET_M) / CHIP_RES_M)
    ) + 1L
    row_start <- as.integer(
      round((MAX_OFFSET_M - offset_y) / CHIP_RES_M)
    ) + 1L
    col_end <- col_start + CHIP_SIZE_M / CHIP_RES_M - 1L
    row_end <- row_start + CHIP_SIZE_M / CHIP_RES_M - 1L
    monthly_fractions[candidate_index, ] <- vapply(
      monthly_integrals,
      function(integral) {
        rectangle_sum(
          integral,
          row_start,
          row_end,
          col_start,
          col_end
        ) / cell_count
      },
      numeric(1)
    )
    cropland_fraction[[candidate_index]] <- rectangle_sum(
      crop_integral,
      row_start,
      row_end,
      col_start,
      col_end
    ) / cell_count
  }

  candidates$cropland_fraction <- cropland_fraction
  candidates$monthly_mean_finite_fraction <- rowMeans(monthly_fractions)
  candidates$monthly_q25_finite_fraction <- apply(
    monthly_fractions,
    1,
    stats::quantile,
    probs = 0.25,
    names = FALSE
  )
  candidates$monthly_min_finite_fraction <- apply(
    monthly_fractions,
    1,
    min
  )
  candidates$months_at_least_90pct <- rowSums(monthly_fractions >= 0.90)
  candidates$months_with_no_data <- rowSums(monthly_fractions == 0)
  candidates$distance_from_tower_m <- sqrt(
    candidates$offset_easting_m^2 + candidates$offset_northing_m^2
  )
  candidates$tower_edge_clearance_m <- CHIP_SIZE_M / 2 - pmax(
    abs(candidates$offset_easting_m),
    abs(candidates$offset_northing_m)
  )
  candidates$coverage_score <-
    0.60 * candidates$monthly_mean_finite_fraction +
    0.25 * candidates$monthly_q25_finite_fraction +
    0.15 * candidates$monthly_min_finite_fraction
  candidates$selection_score <-
    candidates$coverage_score +
    0.10 * candidates$cropland_fraction -
    candidates$distance_from_tower_m / 1e7
  candidates
}

# Among windows with enough cropland, prefer those without empty months and with the best coverage.
select_candidate <- function(candidates) {
  maximum_cropland <- max(candidates$cropland_fraction)
  effective_threshold <- min(
    CROPLAND_THRESHOLD,
    maximum_cropland - 0.02
  )
  eligible <- candidates[
    candidates$cropland_fraction >= effective_threshold, ,
    drop = FALSE
  ]
  ordering <- order(
    eligible$months_with_no_data,
    -eligible$monthly_min_finite_fraction,
    -eligible$selection_score,
    -eligible$months_at_least_90pct,
    -eligible$cropland_fraction,
    eligible$distance_from_tower_m
  )
  selected <- eligible[ordering[[1]], , drop = FALSE]
  selected$effective_cropland_threshold <- effective_threshold
  selected$maximum_candidate_cropland_fraction <- maximum_cropland
  selected
}

# Run the search for one site and compare the selection with the window centred on the tower.
search_site <- function(event, site_row) {
  message("Searching spatial windows for ", event$site_id, "...")
  search_grid <- make_search_grid(site_row, event$utm_epsg)
  months <- month_sequence(event$event_start)
  monthly_masks <- lapply(
    months,
    monthly_finite_mask,
    site_id = event$site_id,
    search_template = search_grid$template
  )
  worldcover_path <- file.path(
    worldcover_root,
    sprintf("worldcover_v200_2021_%s_0p001.tif", event$site_id)
  )
  assert_file(worldcover_path)
  landcover <- terra::project(
    terra::rast(worldcover_path),
    search_grid$template,
    method = "near",
    threads = TRUE
  )
  landcover_values <- terra::as.matrix(landcover, wide = TRUE)
  crop_mask <- ifelse(
    is.finite(landcover_values) & landcover_values == CROPLAND_CLASS,
    1,
    0
  )
  candidates <- score_candidates(monthly_masks, crop_mask)
  selected <- select_candidate(candidates)
  centred <- candidates[
    candidates$offset_easting_m == 0 &
      candidates$offset_northing_m == 0, ,
    drop = FALSE
  ]

  candidates$site_id <- event$site_id
  candidates$event_start <- event$event_start
  candidates$event_end <- event$event_end
  candidates$utm_epsg <- event$utm_epsg
  candidates$centre_easting_m <-
    search_grid$tower_xy[[1]] + candidates$offset_easting_m
  candidates$centre_northing_m <-
    search_grid$tower_xy[[2]] + candidates$offset_northing_m

  selected$site_id <- event$site_id
  selected$event_start <- event$event_start
  selected$event_end <- event$event_end
  selected$utm_epsg <- event$utm_epsg
  selected$tower_easting_m <- search_grid$tower_xy[[1]]
  selected$tower_northing_m <- search_grid$tower_xy[[2]]
  selected$centre_easting_m <-
    search_grid$tower_xy[[1]] + selected$offset_easting_m
  selected$centre_northing_m <-
    search_grid$tower_xy[[2]] + selected$offset_northing_m
  selected$centred_cropland_fraction <- centred$cropland_fraction
  selected$centred_monthly_mean_finite_fraction <-
    centred$monthly_mean_finite_fraction
  selected$centred_monthly_min_finite_fraction <-
    centred$monthly_min_finite_fraction
  selected$centred_months_at_least_90pct <- centred$months_at_least_90pct
  selected$centred_months_with_no_data <- centred$months_with_no_data
  selected$mean_coverage_gain <-
    selected$monthly_mean_finite_fraction -
    centred$monthly_mean_finite_fraction

  list(selected = selected, candidates = candidates)
}

# Search all sites and write the two tables.
run <- function() {
  assert_file(site_path)
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  site_table <- utils::read.csv(site_path, stringsAsFactors = FALSE)
  results <- vector("list", nrow(events))
  for (site_index in seq_len(nrow(events))) {
    event <- events[site_index, , drop = FALSE]
    site <- site_table[
      site_table$site_id == event$site_id, ,
      drop = FALSE
    ]
    if (nrow(site) != 1) {
      stop("Expected one site-coordinate row for ", event$site_id)
    }
    results[[site_index]] <- search_site(event, site)
  }
  selected <- do.call(rbind, lapply(results, `[[`, "selected"))
  candidates <- do.call(rbind, lapply(results, `[[`, "candidates"))
  selected <- selected[, c(
    "site_id",
    "event_start",
    "event_end",
    "utm_epsg",
    "tower_easting_m",
    "tower_northing_m",
    "centre_easting_m",
    "centre_northing_m",
    "offset_easting_m",
    "offset_northing_m",
    "distance_from_tower_m",
    "tower_edge_clearance_m",
    "cropland_fraction",
    "effective_cropland_threshold",
    "maximum_candidate_cropland_fraction",
    "monthly_mean_finite_fraction",
    "monthly_q25_finite_fraction",
    "monthly_min_finite_fraction",
    "months_at_least_90pct",
    "months_with_no_data",
    "coverage_score",
    "selection_score",
    "centred_cropland_fraction",
    "centred_monthly_mean_finite_fraction",
    "centred_monthly_min_finite_fraction",
    "centred_months_at_least_90pct",
    "centred_months_with_no_data",
    "mean_coverage_gain"
  )]
  utils::write.csv(selected, selected_path, row.names = FALSE)
  utils::write.csv(candidates, candidate_path, row.names = FALSE)
  message("Wrote: ", selected_path)
  message("Wrote: ", candidate_path)
  print(selected[, c(
    "site_id",
    "offset_easting_m",
    "offset_northing_m",
    "cropland_fraction",
    "monthly_mean_finite_fraction",
    "monthly_min_finite_fraction",
    "months_at_least_90pct",
    "months_with_no_data",
    "mean_coverage_gain"
  )], row.names = FALSE)
  invisible(0L)
}

# Return a non-zero exit status on error.
status <- tryCatch(
  run(),
  error = function(error) {
    message("ERROR: ", conditionMessage(error))
    2L
  }
)
quit(status = status)
