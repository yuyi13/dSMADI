#!/usr/bin/env Rscript
# Script: step6.2_compare_modis_viirs_ndvi.R
# Objective: Extract daily MODIS and VIIRS NDVI at the 12 OzFlux towers, flag outliers, and compare the two sensors by site and year.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-06-20
# Last updated: 2026-12-25
# Inputs: Site table ancillary/study_sites.csv; daily MODIS and VIIRS NDVI GeoTIFFs; download inventory files of step 6.1.
# Outputs: <store>/2_viirs_ndvi_nbar/comparison/ CSV files.
# Usage: Rscript scripts/analysis/step6.2_compare_modis_viirs_ndvi.R
# Dependencies: R package terra

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

# Site table of this repository, found from the place of this script. R writes a space in the path
# of the script as ~+~.
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
SITE_CSV    <- file.path(dirname(script_file), "..", "..", "ancillary", "study_sites.csv")

# Folders, years and the expected number of site days in the download inventory (12 sites of 3,166
# days).
MODIS_ROOT <- "/g/data/ym05/agri_drought/2_modis_ndvi_nbar"
VIIRS_ROOT <- file.path(
  "/scratch/os22/yy4778",
  "agri_drought",
  "2_viirs_ndvi_nbar"
)
COMPARISON_DIR <- file.path(VIIRS_ROOT, "comparison")
ANALYSIS_YEARS <- 2016:2023
EXPECTED_DOWNLOAD_ROWS <- 12L * 3166L

# A matched pair counts as an outlier when its difference lies more than three robust standard
# deviations from the median difference of the site.
OUTLIER_MAD_MULTIPLIER <- 3
OUTLIER_MIN_SITE_N <- 8L

# Days with both NDVI values.
matched_pair_rows <- function(data_df) {
  is.finite(data_df$modis_ndvi) &
    is.finite(data_df$viirs_ndvi) &
    is.finite(data_df$delta_ndvi)
}

# Means, bias, unbiased and total root mean square error and correlation of the matched days.
calculate_metrics <- function(data_df) {
  matched <- data_df[
    matched_pair_rows(data_df), ,
    drop = FALSE
  ]
  matched_n <- nrow(matched)

  correlation <- if (matched_n > 1L) {
    suppressWarnings(
      cor(matched$modis_ndvi, matched$viirs_ndvi)
    )
  } else {
    NA_real_
  }

  data.frame(
    n           = matched_n,
    modis_mean  = if (matched_n > 0L) {
      mean(matched$modis_ndvi)
    } else {
      NA_real_
    },
    viirs_mean  = if (matched_n > 0L) {
      mean(matched$viirs_ndvi)
    } else {
      NA_real_
    },
    bias        = if (matched_n > 0L) {
      mean(matched$delta_ndvi)
    } else {
      NA_real_
    },
    median_bias = if (matched_n > 0L) {
      median(matched$delta_ndvi)
    } else {
      NA_real_
    },
    ubrmse      = if (matched_n > 1L) {
      sd(matched$delta_ndvi)
    } else {
      NA_real_
    },
    rmse        = if (matched_n > 0L) {
      sqrt(mean(matched$delta_ndvi^2))
    } else {
      NA_real_
    },
    correlation = correlation
  )
}

# Median, robust standard deviation and outlier threshold of a set of differences. The interquartile
# range replaces the median absolute deviation when the latter is zero.
robust_delta_parameters <- function(
  delta_values,
  mad_multiplier = OUTLIER_MAD_MULTIPLIER
) {
  finite_delta <- delta_values[is.finite(delta_values)]
  if (length(finite_delta) < 3L) {
    return(
      list(
        center    = NA_real_,
        scale     = NA_real_,
        threshold = NA_real_
      )
    )
  }

  center <- median(finite_delta)
  scale <- stats::mad(
    finite_delta,
    center = center,
    constant = 1.4826,
    na.rm = TRUE
  )
  if (!is.finite(scale) || scale <= 0) {
    scale <- stats::IQR(
      finite_delta,
      na.rm = TRUE
    ) / 1.349
  }
  if (!is.finite(scale) || scale <= 0) {
    return(
      list(
        center    = center,
        scale     = NA_real_,
        threshold = NA_real_
      )
    )
  }

  list(
    center    = center,
    scale     = scale,
    threshold = mad_multiplier * scale
  )
}

# Mark the outliers of every site. A site with fewer than eight pairs uses the values of all sites.
flag_scatter_outliers <- function(
  data_df,
  group_column = "siteid",
  min_group_n = OUTLIER_MIN_SITE_N,
  mad_multiplier = OUTLIER_MAD_MULTIPLIER
) {
  required_columns <- c(
    group_column,
    "modis_ndvi",
    "viirs_ndvi",
    "delta_ndvi"
  )
  missing_columns <- setdiff(
    required_columns,
    names(data_df)
  )
  if (length(missing_columns) > 0L) {
    stop(
      sprintf(
        "Cannot flag scatter outliers; missing columns: %s",
        paste(missing_columns, collapse = ", ")
      )
    )
  }

  output <- data_df
  output$scatter_outlier <- FALSE
  output$outlier_delta_center <- NA_real_
  output$outlier_delta_scale <- NA_real_
  output$outlier_delta_threshold <- NA_real_
  if (nrow(output) == 0L) {
    return(output)
  }

  matched_rows <- matched_pair_rows(output)
  global_parameters <- robust_delta_parameters(
    output$delta_ndvi[matched_rows],
    mad_multiplier = mad_multiplier
  )
  group_values <- unique(output[[group_column]])

  for (group_value in group_values) {
    group_match <- output[[group_column]] == group_value
    group_rows <- group_match & matched_rows
    if (!any(group_rows)) {
      next
    }

    group_delta <- output$delta_ndvi[group_rows]
    group_parameters <- if (
      sum(is.finite(group_delta)) >= min_group_n
    ) {
      robust_delta_parameters(
        group_delta,
        mad_multiplier = mad_multiplier
      )
    } else {
      global_parameters
    }
    if (
      !is.finite(group_parameters$threshold) ||
        group_parameters$threshold <= 0
    ) {
      next
    }

    output$outlier_delta_center[group_rows] <-
      group_parameters$center
    output$outlier_delta_scale[group_rows] <-
      group_parameters$scale
    output$outlier_delta_threshold[group_rows] <-
      group_parameters$threshold
    output$scatter_outlier[group_rows] <-
      abs(output$delta_ndvi[group_rows] - group_parameters$center) >
      group_parameters$threshold
  }

  output
}

# Table without rows, for a site and year without matched files.
empty_extraction <- function() {
  data.frame(
    date       = as.Date(character()),
    year       = integer(),
    sitename   = character(),
    siteid     = character(),
    modis_ndvi = numeric(),
    viirs_ndvi = numeric(),
    delta_ndvi = numeric(),
    stringsAsFactors = FALSE
  )
}

# Daily values of both sensors at one tower for one year; values outside -1 to 1 are set to missing.
extract_site_year <- function(site_row, year) {
  year_start <- as.Date(sprintf("%d-01-01", year))
  year_end <- as.Date(sprintf("%d-12-31", year))
  dates <- seq(year_start, year_end, by = "day")

  modis_dir <- file.path(MODIS_ROOT, site_row$sitename)
  viirs_dir <- file.path(VIIRS_ROOT, site_row$sitename)
  modis_files <- file.path(
    modis_dir,
    sprintf(
      "MCD43A4_NDVI_NBAR_%s.tif",
      format(dates, "%Y%m%d")
    )
  )
  viirs_files <- file.path(
    viirs_dir,
    sprintf(
      "VNP43IA4_NDVI_NBAR_%s.tif",
      format(dates, "%Y%m%d")
    )
  )
  available <- file.exists(modis_files) & file.exists(viirs_files)
  if (!any(available)) {
    return(empty_extraction())
  }

  tower <- terra::vect(
    data.frame(
      lon = site_row$lon,
      lat = site_row$lat
    ),
    geom = c("lon", "lat"),
    crs = "EPSG:4326"
  )
  modis_stack <- terra::rast(modis_files[available])
  viirs_stack <- terra::rast(viirs_files[available])
  modis_ndvi <- as.numeric(
    terra::extract(
      modis_stack,
      tower
    )[1, -1, drop = TRUE]
  )
  viirs_ndvi <- as.numeric(
    terra::extract(
      viirs_stack,
      tower
    )[1, -1, drop = TRUE]
  )

  modis_ndvi[
    modis_ndvi < -1 | modis_ndvi > 1
  ] <- NA_real_
  viirs_ndvi[
    viirs_ndvi < -1 | viirs_ndvi > 1
  ] <- NA_real_

  data.frame(
    date       = dates[available],
    year       = year,
    sitename   = site_row$sitename,
    siteid     = site_row$siteid,
    modis_ndvi = modis_ndvi,
    viirs_ndvi = viirs_ndvi,
    delta_ndvi = modis_ndvi - viirs_ndvi,
    stringsAsFactors = FALSE
  )
}

# Metrics for each group of rows.
summarise_groups <- function(data_df, group_columns) {
  group_id <- interaction(
    data_df[group_columns],
    drop = TRUE,
    lex.order = TRUE
  )
  grouped_data <- split(data_df, group_id)
  summary_rows <- lapply(grouped_data, function(group_df) {
    group_values <- group_df[
      1,
      group_columns,
      drop = FALSE
    ]
    cbind(
      group_values,
      calculate_metrics(group_df)
    )
  })
  output <- do.call(rbind, summary_rows)
  row.names(output) <- NULL
  output
}

# Join the inventory files of all download tasks.
consolidate_inventory <- function(comparison_dir) {
  inventory_dir <- file.path(VIIRS_ROOT, "_inventory")
  inventory_files <- list.files(
    inventory_dir,
    pattern = "^[A-Za-z]+_20(1[5-9]|2[0-4])\\.csv$",
    full.names = TRUE
  )
  if (length(inventory_files) == 0L) {
    stop("No per-task inventory CSV files were found.")
  }

  inventory_rows <- lapply(
    inventory_files,
    read.csv,
    stringsAsFactors = FALSE
  )
  inventory_df <- do.call(rbind, inventory_rows)
  inventory_df <- inventory_df[
    order(
      inventory_df$siteid,
      inventory_df$date
    ), ,
    drop = FALSE
  ]
  write.csv(
    inventory_df,
    file.path(
      comparison_dir,
      "download_inventory.csv"
    ),
    row.names = FALSE
  )
  invisible(inventory_df)
}

# Stop unless every expected site day was downloaded and its file exists.
validate_inventory <- function(
  inventory_df,
  expected_rows = EXPECTED_DOWNLOAD_ROWS
) {
  required_columns <- c(
    "date",
    "siteid",
    "path",
    "status"
  )
  missing_columns <- setdiff(
    required_columns,
    names(inventory_df)
  )
  if (length(missing_columns) > 0L) {
    stop(
      sprintf(
        "Inventory is missing columns: %s",
        paste(missing_columns, collapse = ", ")
      )
    )
  }
  if (nrow(inventory_df) != expected_rows) {
    stop(
      sprintf(
        "Inventory has %d rows; expected %d.",
        nrow(inventory_df),
        expected_rows
      )
    )
  }
  if (anyDuplicated(inventory_df[c("siteid", "date")]) > 0L) {
    stop("Inventory contains duplicate site-date rows.")
  }
  valid_status <- inventory_df$status %in% c(
    "downloaded",
    "skipped_valid"
  )
  if (!all(valid_status)) {
    stop("Inventory contains failed or unknown statuses.")
  }
  missing_files <- !file.exists(inventory_df$path)
  if (any(missing_files)) {
    stop(
      sprintf(
        "Inventory references %d missing files.",
        sum(missing_files)
      )
    )
  }
  TRUE
}

# Check the inputs, extract, summarise and write the tables.
main <- function() {
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("The R package 'terra' is required.")
  }

  site_df <- read.csv(
    SITE_CSV,
    stringsAsFactors = FALSE
  )
  dir.create(
    COMPARISON_DIR,
    recursive = TRUE,
    showWarnings = FALSE
  )

  inventory_df <- consolidate_inventory(COMPARISON_DIR)
  validate_inventory(inventory_df)

  extraction_results <- vector(
    "list",
    nrow(site_df) * length(ANALYSIS_YEARS)
  )
  result_index <- 1L
  for (site_index in seq_len(nrow(site_df))) {
    for (year in ANALYSIS_YEARS) {
      message(
        sprintf(
          "Extracting %s %d",
          site_df$siteid[site_index],
          year
        )
      )
      extraction_results[[result_index]] <- extract_site_year(
        site_df[site_index, ],
        year
      )
      result_index <- result_index + 1L
    }
  }
  daily_df <- do.call(
    rbind,
    extraction_results
  )
  if (nrow(daily_df) == 0L) {
    stop("No date-matched MODIS-VIIRS files were found.")
  }
  daily_df <- daily_df[
    order(
      daily_df$siteid,
      daily_df$date
    ), ,
    drop = FALSE
  ]
  daily_df <- flag_scatter_outliers(daily_df)

  metrics_by_site <- summarise_groups(
    daily_df,
    c("sitename", "siteid")
  )
  metrics_by_site_year <- summarise_groups(
    daily_df,
    c("sitename", "siteid", "year")
  )

  write.csv(
    daily_df,
    file.path(
      COMPARISON_DIR,
      "tower_daily_modis_viirs.csv"
    ),
    row.names = FALSE
  )
  write.csv(
    metrics_by_site,
    file.path(
      COMPARISON_DIR,
      "metrics_by_site.csv"
    ),
    row.names = FALSE
  )
  write.csv(
    metrics_by_site_year,
    file.path(
      COMPARISON_DIR,
      "metrics_by_site_year.csv"
    ),
    row.names = FALSE
  )
}

if (sys.nframe() == 0L) {
  main()
}
