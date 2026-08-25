#!/usr/bin/env Rscript
# Script: 8_compare_modis_viirs_ndvi.R
# Objective: Compare daily MODIS and VIIRS NBAR NDVI at the 12 OzFlux tower coordinates.
# Author: Yi Yu
# Created: 2026-06-20
# Last updated: 2026-08-25
# Inputs: 0_study_sites.csv, daily MODIS GeoTIFFs on gdata, and daily VIIRS GeoTIFFs on scratch.
# Outputs: Daily and summary CSV tables plus MODIS-VIIRS comparison PNG figures.
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/analytic_scripts/8_compare_modis_viirs_ndvi.R
# Dependencies: R package terra; figure scripts require R packages ggsci and vioplot

SITE_CSV <- "/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv"
MODIS_ROOT <- "/g/data/ym05/agri_drought/2_modis_ndvi_nbar"
VIIRS_ROOT <- file.path(
  "/scratch/os22/yy4778",
  "agri_drought",
  "2_viirs_ndvi_nbar"
)
COMPARISON_DIR <- file.path(VIIRS_ROOT, "comparison")
FIGURE_DIR <- "/g/data/ym05/agri_drought/figures"
ANALYSIS_YEARS <- 2016:2023
EXPECTED_DOWNLOAD_ROWS <- 12L * 3166L
FIGURE_SCRIPT_DIR <- "/g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au"
SCATTER_FIGURE_SCRIPT <- file.path(
  FIGURE_SCRIPT_DIR,
  "fig_a6_modis_viirs_scatterplot.R"
)
ANNUAL_DIFFERENCE_FIGURE_SCRIPT <- file.path(
  FIGURE_SCRIPT_DIR,
  "fig_a7_modis_viirs_annual_difference.R"
)

sys.source(
  SCATTER_FIGURE_SCRIPT,
  envir = environment()
)
sys.source(
  ANNUAL_DIFFERENCE_FIGURE_SCRIPT,
  envir = environment()
)


matched_pair_rows <- function(data_df) {
  is.finite(data_df$modis_ndvi) &
    is.finite(data_df$viirs_ndvi) &
    is.finite(data_df$delta_ndvi)
}


calculate_metrics <- function(data_df) {
  matched <- data_df[
    matched_pair_rows(data_df),
    ,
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
    ),
    ,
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


main <- function() {
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("The R package 'terra' is required.")
  }
  if (!requireNamespace("ggsci", quietly = TRUE)) {
    stop("The R package 'ggsci' is required.")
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
  dir.create(
    FIGURE_DIR,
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
    ),
    ,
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

  plot_modis_viirs_tower_scatterplot(
    daily_df,
    metrics_by_site
  )
  plot_modis_viirs_annual_difference(daily_df)
}


if (sys.nframe() == 0L) {
  main()
}
