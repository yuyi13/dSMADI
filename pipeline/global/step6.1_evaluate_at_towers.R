#!/usr/bin/env Rscript
# Script: 09_evaluate_transferability.R
# Objective: Evaluate SMADI correlations on a shared three-way sample across flux-footprint, 5 km, and 100 m scales with optional ESI-like data.
# Author: Yi Yu, OpenAI Codex
# Created: 2026-06-20
# Last updated: 2026-08-25
# Inputs: Tower SMADI CSVs, 5 km and default gap-filled-fusion 100 m SMADI rasters, site metadata, and NDVI source.
# Outputs: Independently aggregated weekly series, shared-sample three-way correlations, and availability tables.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability/09_evaluate_transferability.R --ndvi-source modis
# Dependencies: R packages yaml and terra

global_root <- "/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/global_transferability"
source(file.path(global_root, "global_helpers.R"))

calculate_metrics <- function(observed, predicted) {
  keep <- stats::complete.cases(observed, predicted)
  observed <- observed[keep]
  predicted <- predicted[keep]
  n <- length(observed)
  if (n == 0) {
    return(data.frame(
      n = 0,
      correlation = NA_real_
    ))
  }
  correlation <- if (
    n > 1 &&
    stats::sd(observed) > 0 &&
    stats::sd(predicted) > 0
  ) {
    stats::cor(observed, predicted)
  } else {
    NA_real_
  }
  data.frame(
    n = n,
    correlation = correlation
  )
}

weekly_median <- function(data_df, date_column, value_columns) {
  dates <- as.Date(data_df[[date_column]])
  weekday <- as.integer(format(dates, "%u"))
  week <- dates - (weekday - 1)
  groups <- split(seq_len(nrow(data_df)), week)
  rows <- lapply(names(groups), function(week_name) {
    indices <- groups[[week_name]]
    values <- lapply(
      value_columns,
      function(column) finite_median(data_df[[column]][indices])
    )
    names(values) <- value_columns
    data.frame(
      week = as.Date(week_name),
      as.data.frame(values, check.names = FALSE),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

shared_complete_cases <- function(data_df) {
  stats::complete.cases(
    data_df$tower_smadi,
    data_df$moderate_smadi,
    data_df$highres_smadi
  )
}

priestley_taylor_pet <- function(
  netrad,
  ground_heat,
  air_temperature_c,
  pressure_kpa
) {
  available_energy <- netrad - ground_heat
  saturation_vapour_pressure <- 0.6108 * exp(
    17.27 * air_temperature_c / (air_temperature_c + 237.3)
  )
  delta <- 4098 * saturation_vapour_pressure /
    (air_temperature_c + 237.3)^2
  gamma <- 0.000665 * pressure_kpa
  result <- 1.26 * delta / (delta + gamma) * available_energy
  invalid <- !is.finite(result) |
    !is.finite(available_energy) |
    available_energy <= 0 |
    !is.finite(air_temperature_c) |
    !is.finite(pressure_kpa) |
    pressure_kpa <= 0
  result[invalid] <- NA
  result
}

esi_like_pt <- function(actual_le, pet_latent_heat) {
  result <- actual_le / pet_latent_heat
  result[
    !is.finite(result) |
    !is.finite(actual_le) |
    !is.finite(pet_latent_heat) |
    pet_latent_heat <= 0
  ] <- NA
  result
}

files_to_map <- function(root, pattern = "\\.tif$") {
  files <- list.files(
    root,
    pattern = pattern,
    recursive = TRUE,
    full.names = TRUE
  )
  dates <- dates_from_paths(files)
  keep <- !is.na(dates)
  files <- files[keep]
  dates <- dates[keep]
  files <- files[!duplicated(dates)]
  dates <- dates[!duplicated(dates)]
  stats::setNames(files, as.character(dates))
}

extract_raster_values <- function(path_map, dates, longitude, latitude) {
  values <- rep(NA_real_, length(dates))
  for (index in seq_along(dates)) {
    key <- as.character(dates[[index]])
    path <- if (key %in% names(path_map)) {
      unname(path_map[[key]])
    } else {
      NULL
    }
    if (!is.null(path) && file.exists(path)) {
      values[[index]] <- extract_raster_point(
        terra::rast(path),
        longitude,
        latitude
      )
    }
  }
  values
}

site_path_maps <- function(config, site_id, ndvi_source) {
  list(
    moderate_smadi = files_to_map(file.path(
      config$paths$scratch_root, "indices", "moderate",
      ndvi_source, site_id, "smadi_log"
    )),
    highres_smadi = files_to_map(file.path(
      config$paths$scratch_root, "indices", "highres",
      config$indices$highres_fusion_variant,
      ndvi_source, site_id, "smadi_log"
    ))
  )
}

evaluate_site <- function(config, site, ndvi_source) {
  tower_path <- file.path(
    config$paths$result_root, "tower",
    sprintf("tower_smadi_%s_%s.csv", ndvi_source, site$site_id)
  )
  tower <- utils::read.csv(tower_path, stringsAsFactors = FALSE)
  tower$date <- as.Date(tower$date)
  maps <- site_path_maps(config, site$site_id, ndvi_source)
  extracted <- lapply(
    maps,
    extract_raster_values,
    dates = tower$date,
    longitude = site$location_long,
    latitude = site$location_lat
  )
  daily <- data.frame(
    date = tower$date,
    site_id = site$site_id,
    tower_smadi = tower$smadi_log,
    moderate_smadi = extracted$moderate_smadi,
    highres_smadi = extracted$highres_smadi,
    actual_le = tower$actual_le,
    netrad = tower$netrad,
    ground_heat = tower$g_f_mds,
    air_temperature_c = tower$ta_f,
    pressure_kpa = tower$pa_f,
    stringsAsFactors = FALSE
  )
  daily$pet_latent_heat_pt <- priestley_taylor_pet(
    daily$netrad,
    daily$ground_heat,
    daily$air_temperature_c,
    daily$pressure_kpa
  )
  daily$esi_like_pt <- esi_like_pt(
    daily$actual_le,
    daily$pet_latent_heat_pt
  )
  value_columns <- setdiff(names(daily), c("date", "site_id"))
  weekly <- weekly_median(daily, "date", value_columns)
  weekly$site_id <- site$site_id
  weekly$ndvi_source <- ndvi_source
  weekly
}

smadi_correlation_rows <- function(data_df) {
  selected <- data_df[shared_complete_cases(data_df), , drop = FALSE]
  comparisons <- list(
    footprint_vs_5km  = c("tower_smadi", "moderate_smadi"),
    footprint_vs_100m = c("tower_smadi", "highres_smadi"),
    `5km_vs_100m`     = c("moderate_smadi", "highres_smadi")
  )
  rows <- lapply(names(comparisons), function(comparison) {
    columns <- comparisons[[comparison]]
    cbind(
      comparison = comparison,
      calculate_metrics(
        selected[[columns[[1]]]],
        selected[[columns[[2]]]]
      )
    )
  })
  do.call(rbind, rows)
}

metric_rows_for_site <- function(weekly, site_id) {
  selected <- weekly[weekly$site_id == site_id, , drop = FALSE]
  cbind(site_id = site_id, smadi_correlation_rows(selected))
}

run_evaluation <- function(arguments = commandArgs(trailingOnly = TRUE)) {
  args <- parse_cli_args(arguments, defaults = list(ndvi_source = "modis"))
  if (!args$ndvi_source %in% c("modis", "viirs")) {
    stop("--ndvi-source must be modis or viirs.")
  }
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("The terra package is required.")
  }
  config <- read_workflow_config(file.path(global_root, "workflow_config.yaml"))
  sites <- read_sites(config$paths$source_site_csv)
  if (!is.null(args$site_id)) {
    sites <- site_row(sites, args$site_id)
  }
  weekly_rows <- lapply(
    seq_len(nrow(sites)),
    function(index) evaluate_site(config, sites[index, , drop = FALSE], args$ndvi_source)
  )
  weekly <- do.call(rbind, weekly_rows)
  site_ids <- unique(weekly$site_id)
  metrics_by_site <- do.call(
    rbind,
    lapply(site_ids, function(site_id) metric_rows_for_site(weekly, site_id))
  )
  metrics_overall <- smadi_correlation_rows(weekly)
  availability <- do.call(
    rbind,
    lapply(site_ids, function(site_id) {
      selected <- weekly[weekly$site_id == site_id, , drop = FALSE]
      data.frame(
        site_id = site_id,
        weekly_rows = nrow(selected),
        shared_smadi_rows = sum(shared_complete_cases(selected)),
        footprint_smadi_rows = sum(is.finite(selected$tower_smadi)),
        smadi_5km_rows = sum(is.finite(selected$moderate_smadi)),
        smadi_100m_rows = sum(is.finite(selected$highres_smadi)),
        esi_like_pt_rows = sum(is.finite(selected$esi_like_pt))
      )
    })
  )
  output_root <- file.path(
    config$paths$result_root, "evaluation", args$ndvi_source
  )
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    weekly,
    file.path(output_root, "weekly_matched.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    metrics_by_site,
    file.path(output_root, "metrics_by_site.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    metrics_overall,
    file.path(output_root, "metrics_overall.csv"),
    row.names = FALSE,
    na = ""
  )
  utils::write.csv(
    availability,
    file.path(output_root, "availability_by_site.csv"),
    row.names = FALSE,
    na = ""
  )
  message("Evaluation tables written to ", output_root)
  invisible(0)
}

if (sys.nframe() == 0) {
  status <- tryCatch(
    run_evaluation(),
    error = function(error) {
      message("ERROR: ", conditionMessage(error))
      2
    }
  )
  quit(status = status)
}
