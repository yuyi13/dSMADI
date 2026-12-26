#!/usr/bin/env Rscript
# Script: step5.1_calculate_smadi.R
# Objective: Calculate the condition indices and the SMADI of one site at 5 km, 100 m, and tower scale.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-06-20
# Last updated: 2026-12-25
# Inputs: SMAP surface soil moisture (step 1.2), tower tables (2.3), gap-filled 5 km LST and NDVI (3.1), and fused 100 m LST and NDVI (4.1).
# Outputs: <scratch_root>/indices/ (monthly bounds and daily rasters), <scratch_root>/inventory/indices/, and <result_root>/tower/.
# Usage: Rscript pipeline/global/step5.1_calculate_smadi.R --site-id US-Mo3 [--ndvi-source modis|viirs] [--scale moderate|highres|tower|all] [--overwrite]
# Dependencies: R packages yaml and terra

# Folder of the workflow. The tests define workflow_root before they source this script.
if (!exists("workflow_root")) {
  script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
  # R writes a space in the path of the script as ~+~.
  script_file   <- gsub("~+~", " ", script_file, fixed = TRUE)
  workflow_root <- dirname(normalizePath(script_file))
}
source(file.path(workflow_root, "functions", "global_helpers.R"))

# Version of the inputs and settings behind each NDVI source, written to the inventories and
# checked by step 7.1.
SMADI_PROCESSING_VERSIONS <- c(
  modis = "smadi_global_modis_lst_ndvi_sg31_sg3m_v6",
  viirs = "smadi_global_vnp43ia4_all_processed_lst_sg31_sg3m_v5"
)

# Return the processing version of one NDVI source.
smadi_processing_version <- function(ndvi_source) {
  if (!ndvi_source %in% names(SMADI_PROCESSING_VERSIONS)) {
    stop(sprintf("Unsupported NDVI source: %s", ndvi_source))
  }
  unname(SMADI_PROCESSING_VERSIONS[[ndvi_source]])
}

# Limit a condition index to its accepted range. The lower limit above zero keeps the division
# by VCI finite.
clamp_ci <- function(x, lower = 0.025, upper = 0.975) {
  if (inherits(x, "SpatRaster")) {
    x[!is.finite(x)] <- NA
    return(terra::clamp(
      x,
      lower  = lower,
      upper  = upper,
      values = TRUE
    ))
  }
  result <- pmax(lower, pmin(upper, x))
  result[!is.finite(result)] <- NA
  result
}

# Reversed soil moisture condition index: 1 in the driest and 0 in the wettest state.
calculate_rsmci <- function(sm, sm_min, sm_max) {
  denominator <- sm_max - sm_min
  result      <- 1 - (sm - sm_min) / denominator
  result[denominator == 0 | !is.finite(result)] <- NA
  result
}

# Reversed temperature condition index: 1 in the hottest and 0 in the coolest state.
calculate_rtci <- function(lst, lst_min, lst_max) {
  denominator <- lst_max - lst_min
  result      <- (lst - lst_min) / denominator
  result[denominator == 0 | !is.finite(result)] <- NA
  result
}

# Vegetation condition index: 1 at the greenest and 0 at the least green state.
calculate_vci <- function(ndvi, ndvi_min, ndvi_max) {
  denominator <- ndvi_max - ndvi_min
  result      <- (ndvi - ndvi_min) / denominator
  result[denominator == 0 | !is.finite(result)] <- NA
  result
}

# SMADI = rSMCI * rTCI / VCI, with the VCI of a later date.
calculate_smadi_raw <- function(rsmci, rtci, vci_lagged) {
  result <- rsmci * rtci / vci_lagged
  result[vci_lagged <= 0 | !is.finite(result)] <- NA
  result
}

# Logarithmic scaling of SMADI.
calculate_smadi_log <- function(smadi_raw, base = 40) {
  result <- log(smadi_raw + 1, base = base)
  result[smadi_raw < 0 | !is.finite(result)] <- NA
  result
}

# Give each date the VCI that is lag_days later, or NA when that date is absent.
lag_vci_forward <- function(dates, vci, lag_days = 14) {
  target_dates <- as.Date(dates) + lag_days
  match_index  <- match(target_dates, as.Date(dates))
  result       <- vci[match_index]
  result[is.na(match_index)] <- NA
  result
}

# Index raster files by the date in their names; the first file of a date is kept.
named_file_map <- function(files) {
  dates <- dates_from_paths(files)
  keep  <- !is.na(dates)
  files <- files[keep]
  dates <- dates[keep]
  files <- files[!duplicated(dates)]
  dates <- dates[!duplicated(dates)]
  stats::setNames(files, as.character(dates))
}

# Return the file of one date, or NULL when there is none.
map_value <- function(file_map, key) {
  key <- as.character(key)
  if (!key %in% names(file_map)) {
    return(NULL)
  }
  unname(file_map[[key]])
}

# Find a band by name or number and stop with the file name when it is absent.
raster_band_index <- function(raster, band, path) {
  if (is.character(band)) {
    band_index <- match(band, names(raster))
    if (is.na(band_index)) {
      stop(sprintf(
        "Band '%s' is absent from %s; available bands: %s.",
        band,
        path,
        paste(names(raster), collapse = ", ")
      ))
    }
  } else {
    band_index <- as.integer(band)
    if (
      length(band_index) != 1 ||
      is.na(band_index) ||
      band_index < 1 ||
      band_index > terra::nlyr(raster)
    ) {
      stop(sprintf("Invalid band index for %s.", path))
    }
  }
  band_index
}

# Read one band of a raster file.
read_raster_band <- function(path, band) {
  raster <- terra::rast(path)
  raster[[raster_band_index(raster, band, path)]]
}

# Write the lower and upper bound of each calendar month, pixel by pixel. Existing bounds are
# reused unless overwrite is TRUE.
monthly_quantile_rasters <- function(
  files,
  output_root,
  variable,
  lower_probability,
  upper_probability,
  overwrite = FALSE,
  band      = 1
) {
  if (length(files) == 0) {
    stop(sprintf("No files supplied for %s climatology.", variable))
  }
  dates   <- dates_from_paths(files)
  outputs <- vector("list", 12)
  for (month in seq_len(12)) {
    selected <- files[as.integer(format(dates, "%m")) == month]
    if (length(selected) == 0) {
      stop(sprintf("No %s files for calendar month %02d.", variable, month))
    }
    lower_path <- file.path(
      output_root,
      sprintf("%s_month%02d_q025.tif", variable, month)
    )
    upper_path <- file.path(
      output_root,
      sprintf("%s_month%02d_q975.tif", variable, month)
    )
    if (
      !file.exists(lower_path) ||
      !file.exists(upper_path) ||
      isTRUE(overwrite)
    ) {
      dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
      first_raster <- terra::rast(selected[[1]])
      band_index <- raster_band_index(
        first_raster,
        band,
        selected[[1]]
      )
      stack <- terra::rast(
        selected,
        lyrs = band_index
      )
      quantiles <- terra::app(
        stack,
        fun = function(x) {
          stats::quantile(
            x,
            probs = c(lower_probability, upper_probability),
            na.rm = TRUE,
            names = FALSE,
            type  = 7
          )
        }
      )
      names(quantiles) <- c("lower", "upper")
      terra::writeRaster(
        quantiles[["lower"]],
        lower_path,
        overwrite = TRUE,
        datatype  = "FLT4S"
      )
      terra::writeRaster(
        quantiles[["upper"]],
        upper_path,
        overwrite = TRUE,
        datatype  = "FLT4S"
      )
    }
    outputs[[month]] <- list(lower = lower_path, upper = upper_path)
  }
  outputs
}

# Write one daily index raster. An existing file is kept unless overwrite is TRUE.
write_index_raster <- function(rst, path, name, overwrite = FALSE) {
  if (file.exists(path) && !isTRUE(overwrite)) {
    return(invisible(path))
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  names(rst) <- name
  terra::writeRaster(
    rst,
    path,
    overwrite = TRUE,
    datatype  = "FLT4S",
    gdal      = c("COMPRESS=DEFLATE", "PREDICTOR=3")
  )
  invisible(path)
}

# List the soil moisture, LST, and NDVI rasters of one site at 5 km (moderate) or 100 m
# (highres).
raster_sources <- function(config, site_id, ndvi_source, scale) {
  ndvi_product <- if (ndvi_source == "modis") {
    "modis_ndvi"
  } else {
    "viirs_ndvi"
  }
  if (scale == "moderate") {
    list(
      sm = list.files(
        file.path(config$paths$scratch_root, "raw", "gee", "smap", site_id),
        pattern = "_0p05\\.tif$", recursive = TRUE, full.names = TRUE
      ),
      lst = list.files(
        file.path(
          config$paths$scratch_root, "prepared", "smadi_inputs",
          "moderate", "modis_lst", site_id
        ),
        pattern = "_sg_0p05\\.tif$", recursive = TRUE, full.names = TRUE
      ),
      ndvi = list.files(
        file.path(
          config$paths$scratch_root, "prepared", "smadi_inputs",
          "moderate", ndvi_product, site_id
        ),
        pattern = "_sg_0p05\\.tif$", recursive = TRUE, full.names = TRUE
      ),
      sm_band        = "sm_surface",
      lst_band       = 1,
      ndvi_band      = 1,
      resolution     = 0.05,
      fusion_variant = "not_applicable"
    )
  } else {
    fusion_variant <- config$indices$highres_fusion_variant
    if (!fusion_variant %in% c("gapfilled", "masked")) {
      stop("indices.highres_fusion_variant must be gapfilled or masked.")
    }
    fusion_root <- sprintf("fused_%s", fusion_variant)
    list(
      sm = list.files(
        file.path(config$paths$scratch_root, "raw", "gee", "smap", site_id),
        pattern = "_0p001\\.tif$", recursive = TRUE, full.names = TRUE
      ),
      lst = list.files(
        file.path(config$paths$scratch_root, fusion_root, "lst", site_id),
        pattern = "_0p001\\.tif$", recursive = TRUE, full.names = TRUE
      ),
      ndvi = list.files(
        file.path(
          config$paths$scratch_root, fusion_root, "ndvi",
          ndvi_source, site_id
        ),
        pattern = "_0p001\\.tif$", recursive = TRUE, full.names = TRUE
      ),
      sm_band        = "sm_surface",
      lst_band       = 1,
      ndvi_band      = 1,
      resolution     = 0.001,
      fusion_variant = fusion_variant
    )
  }
}

# Calculate the monthly bounds and the daily index rasters of one site at one raster scale.
compute_raster_scale <- function(
  config,
  site,
  ndvi_source,
  scale,
  overwrite = FALSE
) {
  sources        <- raster_sources(config, site$site_id, ndvi_source, scale)
  maps           <- lapply(sources[c("sm", "lst", "ndvi")], named_file_map)
  analysis_start <- as.Date(config$dates$analysis_start)
  analysis_end   <- as.Date(config$dates$analysis_end)
  filter_analysis <- function(files) {
    dates <- dates_from_paths(files)
    files[dates >= analysis_start & dates <= analysis_end]
  }
  # The 100 m products are kept apart by fusion variant.
  variant_path <- if (scale == "highres") {
    sources$fusion_variant
  } else {
    character(0)
  }
  climatology_root <- do.call(
    file.path,
    as.list(c(
      config$paths$scratch_root,
      "indices",
      "climatology",
      scale,
      variant_path,
      ndvi_source,
      site$site_id
    ))
  )
  climatologies <- list(
    sm = monthly_quantile_rasters(
      filter_analysis(sources$sm),
      climatology_root,
      "sm",
      config$indices$lower_quantile,
      config$indices$upper_quantile,
      overwrite,
      sources$sm_band
    ),
    lst = monthly_quantile_rasters(
      filter_analysis(sources$lst),
      climatology_root,
      "lst",
      config$indices$lower_quantile,
      config$indices$upper_quantile,
      overwrite,
      sources$lst_band
    ),
    ndvi = monthly_quantile_rasters(
      filter_analysis(sources$ndvi),
      climatology_root,
      "ndvi",
      config$indices$lower_quantile,
      config$indices$upper_quantile,
      overwrite,
      sources$ndvi_band
    )
  )
  dates <- seq(analysis_start, analysis_end, by = "day")
  output_root <- do.call(
    file.path,
    as.list(c(
      config$paths$scratch_root,
      "indices",
      scale,
      variant_path,
      ndvi_source,
      site$site_id
    ))
  )
  inventory <- vector("list", length(dates))
  for (index in seq_along(dates)) {
    day     <- dates[[index]]
    key     <- as.character(day)
    lag_key <- as.character(day + config$dates$vci_lag_days)
    required <- c(
      map_value(maps$sm, key),
      map_value(maps$lst, key),
      map_value(maps$ndvi, lag_key)
    )
    output_paths <- list(
      rsmci = file.path(
        output_root, "rsmci", format(day, "%Y"),
        sprintf("rsmci_%s_%s_%s.tif", scale, site$site_id, format(day, "%Y%m%d"))
      ),
      rtci = file.path(
        output_root, "rtci", format(day, "%Y"),
        sprintf("rtci_%s_%s_%s.tif", scale, site$site_id, format(day, "%Y%m%d"))
      ),
      vci_lagged = file.path(
        output_root, "vci_lagged", format(day, "%Y"),
        sprintf("vci_lagged_%s_%s_%s.tif", scale, site$site_id, format(day, "%Y%m%d"))
      ),
      smadi_raw = file.path(
        output_root, "smadi_raw", format(day, "%Y"),
        sprintf("smadi_raw_%s_%s_%s.tif", scale, site$site_id, format(day, "%Y%m%d"))
      ),
      smadi_log = file.path(
        output_root, "smadi_log", format(day, "%Y"),
        sprintf("smadi_log_%s_%s_%s.tif", scale, site$site_id, format(day, "%Y%m%d"))
      )
    )
    status  <- "missing_source"
    message <- "SM, LST, or date+14 NDVI unavailable"
    if (length(required) == 3 && all(file.exists(required))) {
      result <- tryCatch({
        month     <- as.integer(format(day, "%m"))
        lag_month <- as.integer(format(day + config$dates$vci_lag_days, "%m"))
        sm        <- read_raster_band(required[[1]], sources$sm_band)
        lst       <- read_raster_band(required[[2]], sources$lst_band)
        ndvi      <- read_raster_band(required[[3]], sources$ndvi_band)
        sm_low    <- terra::rast(climatologies$sm[[month]]$lower)
        sm_high   <- terra::rast(climatologies$sm[[month]]$upper)
        lst_low   <- terra::rast(climatologies$lst[[month]]$lower)
        lst_high  <- terra::rast(climatologies$lst[[month]]$upper)
        ndvi_low  <- terra::rast(climatologies$ndvi[[lag_month]]$lower)
        ndvi_high <- terra::rast(climatologies$ndvi[[lag_month]]$upper)
        rsmci <- clamp_ci(
          calculate_rsmci(sm, sm_low, sm_high),
          config$indices$clamp_min,
          config$indices$clamp_max
        )
        rtci <- clamp_ci(
          calculate_rtci(lst, lst_low, lst_high),
          config$indices$clamp_min,
          config$indices$clamp_max
        )
        vci_lagged <- clamp_ci(
          calculate_vci(ndvi, ndvi_low, ndvi_high),
          config$indices$clamp_min,
          config$indices$clamp_max
        )
        smadi_raw <- calculate_smadi_raw(rsmci, rtci, vci_lagged)
        smadi_log <- calculate_smadi_log(smadi_raw, config$indices$log_base)
        validate_raster_grid(smadi_log, site, sources$resolution)
        write_index_raster(rsmci, output_paths$rsmci, "rsmci", overwrite)
        write_index_raster(rtci, output_paths$rtci, "rtci", overwrite)
        write_index_raster(vci_lagged, output_paths$vci_lagged, "vci_lagged", overwrite)
        write_index_raster(smadi_raw, output_paths$smadi_raw, "smadi_raw", overwrite)
        write_index_raster(smadi_log, output_paths$smadi_log, "smadi_log", overwrite)
        c(status = "computed", message = "ok")
      }, error = function(error) {
        c(status = "failed", message = conditionMessage(error))
      })
      status  <- result[["status"]]
      message <- result[["message"]]
    }
    smadi_path <- if (file.exists(output_paths$smadi_log)) {
      output_paths$smadi_log
    } else {
      ""
    }
    inventory[[index]] <- data.frame(
      site_id            = site$site_id,
      ndvi_source        = ndvi_source,
      scale              = scale,
      fusion_variant     = sources$fusion_variant,
      date               = key,
      vci_source_date    = lag_key,
      smadi_path         = smadi_path,
      status             = status,
      message            = message,
      processing_version = smadi_processing_version(ndvi_source),
      stringsAsFactors   = FALSE
    )
  }
  inventory_path <- file.path(
    config$paths$scratch_root, "inventory", "indices",
    sprintf(
      "smadi_%s%s_%s_%s.csv",
      scale,
      if (scale == "highres") {
        sprintf("_%s", sources$fusion_variant)
      } else {
        ""
      },
      ndvi_source,
      site$site_id
    )
  )
  inventory_df <- do.call(rbind, inventory)
  write_inventory(inventory_df, inventory_path)
  failed <- inventory_df$status == "failed"
  if (any(failed)) {
    first_failure <- inventory_df[which(failed)[[1]], , drop = FALSE]
    stop(sprintf(
      paste(
        "%s/%s/%s recorded %d failed date(s).",
        "First failure on %s: %s"
      ),
      site$site_id,
      ndvi_source,
      scale,
      sum(failed),
      first_failure$date,
      first_failure$message
    ))
  }
  invisible(inventory_df)
}

# Quantile of the finite values, or NA when there are none.
finite_quantile <- function(x, probability) {
  x <- x[is.finite(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  as.numeric(stats::quantile(x, probability, na.rm = TRUE, names = FALSE))
}

# Read the value at one point from the raster of each date.
extract_raster_series <- function(file_map, dates, longitude, latitude) {
  values <- rep(NA_real_, length(dates))
  for (index in seq_along(dates)) {
    path <- map_value(file_map, dates[[index]])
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

# List the gap-filled fused NDVI rasters, which supply the vegetation term at the tower.
tower_ndvi_files <- function(config, site_id, ndvi_source) {
  list.files(
    file.path(
      config$paths$scratch_root, "fused_gapfilled", "ndvi",
      ndvi_source, site_id
    ),
    pattern    = "_0p001\\.tif$",
    recursive  = TRUE,
    full.names = TRUE
  )
}

# Calculate the index at the flux footprint from tower soil moisture, tower LST, and the fused
# NDVI of the tower pixel.
compute_tower_scale <- function(config, site, ndvi_source) {
  tower_path <- file.path(
    config$paths$scratch_root, "prepared", "fluxnet",
    sprintf("%s_tower_daily.csv", site$site_id)
  )
  tower      <- utils::read.csv(tower_path, stringsAsFactors = FALSE)
  tower$date <- as.Date(tower$date)
  keep <- tower$date >= as.Date(config$dates$analysis_start) &
    tower$date <= as.Date(config$dates$analysis_end)
  tower      <- tower[keep, , drop = FALSE]
  ndvi_files <- tower_ndvi_files(config, site$site_id, ndvi_source)
  ndvi_map   <- named_file_map(ndvi_files)
  extraction_dates <- sort(unique(c(
    tower$date,
    tower$date + config$dates$vci_lag_days
  )))
  ndvi_values <- extract_raster_series(
    ndvi_map,
    extraction_dates,
    site$lon,
    site$lat
  )
  names(ndvi_values) <- as.character(extraction_dates)
  tower$ndvi <- ndvi_values[as.character(tower$date)]
  tower$ndvi_lagged <- ndvi_values[
    as.character(tower$date + config$dates$vci_lag_days)
  ]
  tower$ndvi_spatial_source <- "fused_gapfilled_100m_tower_pixel"
  tower$month               <- as.integer(format(tower$date, "%m"))
  tower$lag_month <- as.integer(format(
    tower$date + config$dates$vci_lag_days,
    "%m"
  ))
  tower$rsmci      <- NA_real_
  tower$rtci       <- NA_real_
  tower$vci_lagged <- NA_real_
  for (month in seq_len(12)) {
    selected     <- tower$month == month
    lag_selected <- tower$lag_month == month
    sm_low       <- finite_quantile(tower$tower_sm[selected], config$indices$lower_quantile)
    sm_high      <- finite_quantile(tower$tower_sm[selected], config$indices$upper_quantile)
    lst_low      <- finite_quantile(tower$tower_lst[selected], config$indices$lower_quantile)
    lst_high     <- finite_quantile(tower$tower_lst[selected], config$indices$upper_quantile)
    ndvi_low <- finite_quantile(ndvi_values[
      as.integer(format(extraction_dates, "%m")) == month
    ], config$indices$lower_quantile)
    ndvi_high <- finite_quantile(ndvi_values[
      as.integer(format(extraction_dates, "%m")) == month
    ], config$indices$upper_quantile)
    tower$rsmci[selected] <- clamp_ci(
      calculate_rsmci(tower$tower_sm[selected], sm_low, sm_high),
      config$indices$clamp_min,
      config$indices$clamp_max
    )
    tower$rtci[selected] <- clamp_ci(
      calculate_rtci(tower$tower_lst[selected], lst_low, lst_high),
      config$indices$clamp_min,
      config$indices$clamp_max
    )
    tower$vci_lagged[lag_selected] <- clamp_ci(
      calculate_vci(
        tower$ndvi_lagged[lag_selected],
        ndvi_low,
        ndvi_high
      ),
      config$indices$clamp_min,
      config$indices$clamp_max
    )
  }
  tower$smadi_raw <- calculate_smadi_raw(
    tower$rsmci,
    tower$rtci,
    tower$vci_lagged
  )
  tower$smadi_log <- calculate_smadi_log(
    tower$smadi_raw,
    config$indices$log_base
  )
  output_path <- file.path(
    config$paths$result_root, "tower",
    sprintf("tower_smadi_%s_%s.csv", ndvi_source, site$site_id)
  )
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(tower, output_path, row.names = FALSE, na = "")
  invisible(tower)
}

# Read the options and run the requested scales for one site.
run_smadi <- function(arguments = commandArgs(trailingOnly = TRUE)) {
  args <- parse_cli_args(
    arguments,
    defaults = list(
      ndvi_source = "modis",
      scale       = "all",
      overwrite   = FALSE
    )
  )
  if (is.null(args$site_id)) {
    stop("--site-id is required.")
  }
  if (!args$ndvi_source %in% c("modis", "viirs")) {
    stop("--ndvi-source must be modis or viirs.")
  }
  if (!args$scale %in% c("moderate", "highres", "tower", "all")) {
    stop("--scale must be moderate, highres, tower, or all.")
  }
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("The terra package is required.")
  }
  config <- read_workflow_config(file.path(workflow_root, "workflow_config.yaml"))
  sites  <- read_sites(config$paths$site_table)
  site   <- site_row(sites, args$site_id)
  requested <- if (args$scale == "all") {
    c("moderate", "highres", "tower")
  } else {
    args$scale
  }
  if ("moderate" %in% requested) {
    compute_raster_scale(config, site, args$ndvi_source, "moderate", args$overwrite)
  }
  if ("highres" %in% requested) {
    compute_raster_scale(config, site, args$ndvi_source, "highres", args$overwrite)
  }
  if ("tower" %in% requested) {
    compute_tower_scale(config, site, args$ndvi_source)
  }
  invisible(0)
}

if (sys.nframe() == 0) {
  status <- tryCatch(
    run_smadi(),
    error = function(error) {
      message("ERROR: ", conditionMessage(error))
      2
    }
  )
  quit(status = status)
}
