#!/usr/bin/env Rscript
# Script: extract_tower_and_distributions.R
# Objective: Extract the source data of Figs. 8, 12, 13, 15, 16 and S5 to S8: the site distributions of spatial variability and relative importance, and the tower series of SMADI, ESI, LST and NDVI.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-22
# Inputs: The processing store named by DSMADI_DATA_ROOT: extracted tower series, spatial variability, relative importance, irrigation masks, tower fluxes with ESI, and the comparison of MODIS and VIIRS NDVI.
# Outputs: scripts/figures/source_data/fig{08,12,13,15,16,S05,S06,S07,S08}_*.csv
# Usage: sourced by scripts/analysis/step9.1_extract_figure_source_data.R, which calls extract_fig<NN>(data_root, layers_root, out_dir)
# Dependencies: R packages terra, sm; extraction_helpers.R

# ----------------------------------------------------------------------------
# Readers shared by several figures (named after the first figure that uses
# them)
# ----------------------------------------------------------------------------

# Names and codes of the 12 OzFlux sites in the order of the site table, which
# sets the panel letters (a) to (l) of the 12-site figures.
fig08_read_sites <- function(data_root) {
  site_file <- file.path(data_root, "agri_drought", "code", "analytic_scripts", "0_study_sites.csv")
  utils::read.csv(site_file, stringsAsFactors = FALSE)[, c("sitename", "siteid")]
}

# Daily values extracted at one tower: in situ and satellite LST, NDVI, 5 km
# SMADI and 100 m dSMADI. Infinite values are treated as missing.
fig12_read_extracted <- function(data_root, sitename) {
  file_name <- paste0(sitename, "_extracted_data.csv")
  daily     <- utils::read.csv(file.path(data_root, "agri_drought", "4_smadi_extracted", "in_situ", "extracted", file_name))
  daily$date           <- as.Date(substr(daily$time_utc, 1, 10))
  daily[daily == Inf]  <- NA
  daily[daily == -Inf] <- NA
  daily
}

# Daily condition indices of one tower. The column vci_lag holds the VCI
# observed 14 days later, which enters SMADI because vegetation responds to
# drought with a delay.
fig12_read_tower_indices <- function(data_root, sitename) {
  file_name <- paste0(sitename, "_ci_in_situ.csv")
  daily     <- utils::read.csv(file.path(data_root, "agri_drought", "4_smadi_extracted", "in_situ", "ci", file_name))
  daily$date    <- as.Date(substr(daily$time_utc, 1, 10))
  daily$vci_lag <- c(daily$vci_ub[-seq_len(14)], rep(NA, 14))
  daily
}

# Median of the available values; NA when there is none.
fig12_median <- function(values) {
  if (all(is.na(values))) {
    return(NA_real_)
  }
  stats::median(values, na.rm = TRUE)
}

# Medians of the named columns over weeks that start on Sunday.
fig12_weekly_medians <- function(daily, columns) {
  week_start <- daily$date - as.integer(format(daily$date, "%w"))
  stats::aggregate(daily[columns], by = list(week_start = week_start), FUN = fig12_median)
}

# ----------------------------------------------------------------------------
# Fig. 8: raincloud plots of spatial variability
# ----------------------------------------------------------------------------

# Horizontal centres of the box plots and point clouds, and the settings of
# the point sample: 0.05% of the pixels, drawn with a fixed seed.
FIG08_BOX_AT          <- c(dSMADI = 1.18, ESI = 1.82)
FIG08_SAMPLE_FRACTION <- 0.0005
FIG08_JITTER          <- 0.12
FIG08_SEED            <- 13

# Spatial variability of one index at every pixel of a site tile: the standard
# deviation of the median climatology in a window of 101 x 101 pixels, about
# 10 km x 10 km as in the paper.
fig08_read_spatial_sd <- function(data_root, sitename, index) {
  file_name <- paste0(index, "_clim_SD_101x101.tif")
  layer     <- terra::rast(file.path(data_root, "agri_drought", "5_spatial_stats", "spatial_var_local", sitename, file_name))
  values    <- terra::values(layer, mat = FALSE)
  values[is.finite(values)]
}

# Outline of a half-violin, computed as the R package vioplot does: the density
# curve of sm::sm.density() at 100 points between the extremes, scaled to a
# largest width of 0.4 plot units.
fig08_violin_outline <- function(values) {
  curve <- sm::sm.density(values, xlim = range(values), display = "none")
  data.frame(value = curve$eval.points, half_width = 0.4 * curve$estimate / max(curve$estimate))
}

# Density outlines, box statistics and a point sample per site and index. Each
# index is rescaled to 0-1 with its range over the 12 sites.
extract_fig08 <- function(data_root, layers_root, out_dir) {
  sites     <- fig08_read_sites(data_root)
  indices   <- names(FIG08_BOX_AT)
  sd_values <- list()
  sd_ranges <- list()

  for (index in indices) {
    sd_values[[index]] <- lapply(sites$sitename, function(sitename) fig08_read_spatial_sd(data_root, sitename, index))
    sd_ranges[[index]] <- range(unlist(sd_values[[index]]))
  }

  outlines <- list()
  boxes    <- list()
  points   <- list()
  set.seed(FIG08_SEED)

  for (site_index in seq_len(nrow(sites))) {
    site   <- sites$siteid[site_index]
    scaled <- sapply(
      indices,
      function(index) (sd_values[[index]][[site_index]] - sd_ranges[[index]][1]) / diff(sd_ranges[[index]]),
      simplify = FALSE
    )

    # The order of the random draws is that of the original code: both point
    # samples of the site first, then both sets of horizontal shifts.
    sampled <- lapply(scaled, function(values) {
      values[sample.int(length(values), max(1, ceiling(length(values) * FIG08_SAMPLE_FRACTION)))]
    })
    shifted <- sapply(
      indices,
      function(index) jitter(rep(FIG08_BOX_AT[[index]], length(sampled[[index]])), amount = FIG08_JITTER),
      simplify = FALSE
    )

    for (index in indices) {
      key      <- paste(site, index)
      box_stat <- grDevices::boxplot.stats(scaled[[index]])$stats

      outlines[[key]] <- data.frame(site = site, index = index, fig08_violin_outline(scaled[[index]]))
      points[[key]]   <- data.frame(site = site, index = index, x = shifted[[index]], value = sampled[[index]])
      boxes[[key]]    <- data.frame(
        site          = site,
        index         = index,
        n_pixels      = length(scaled[[index]]),
        lower_whisker = box_stat[1],
        lower_hinge   = box_stat[2],
        median        = box_stat[3],
        upper_hinge   = box_stat[4],
        upper_whisker = box_stat[5],
        sd_low        = sd_ranges[[index]][1],
        sd_high       = sd_ranges[[index]][2]
      )
    }
  }

  box_digits <- c(lower_whisker = 5, lower_hinge = 5, median = 5, upper_hinge = 5, upper_whisker = 5, sd_low = 6, sd_high = 6)
  write_table(do.call(rbind, outlines), file.path(out_dir, "fig08_violin_outlines.csv"), digits = c(value = 5, half_width = 5))
  write_table(do.call(rbind, boxes), file.path(out_dir, "fig08_box_statistics.csv"), digits = box_digits)
  write_table(do.call(rbind, points), file.path(out_dir, "fig08_point_sample.csv"), digits = c(x = 5, value = 5))
}

# ----------------------------------------------------------------------------
# Figs. 12 and 13: weekly time series at four towers
# ----------------------------------------------------------------------------

FIG12_SITES <- c(CPR = "Calperum", RIG = "Ridgefield", WHR = "Whroo", YNC = "Yanco")

# Weekly medians of 5 km SMADI, 100 m dSMADI and OzFlux SMADI. All weeks of
# 2016-2023 are kept, because the printed correlations use all of them.
extract_fig12 <- function(data_root, layers_root, out_dir) {
  columns <- c("smadi_5km", "dsmadi_100m", "smadi_ozflux")
  weekly  <- lapply(names(FIG12_SITES), function(site) {
    daily   <- fig12_read_extracted(data_root, FIG12_SITES[[site]])
    indices <- fig12_read_tower_indices(data_root, FIG12_SITES[[site]])
    stopifnot(identical(daily$date, indices$date))

    # SMADI at the tower: rSMCI x rTCI / lagged VCI, log-transformed with base
    # 40; a lagged VCI of zero gives an infinite value, which is missing.
    daily$dsmadi_100m  <- daily$smadi_100m
    daily$smadi_ozflux <- log(indices$rsmci * indices$rtci / indices$vci_lag + 1, base = 40)
    daily$smadi_ozflux[!is.finite(daily$smadi_ozflux)] <- NA
    data.frame(site = site, fig12_weekly_medians(daily, columns))
  })

  write_table(do.call(rbind, weekly), file.path(out_dir, "fig12_weekly_smadi.csv"), digits = c(smadi_5km = 5, dsmadi_100m = 5, smadi_ozflux = 5))
}

FIG13_PERIOD <- as.Date(c("2016-01-01", "2022-03-31"))

# Weekly medians of 5 km SMADI, 100 m dSMADI and the daily OzFlux ESI, AET and
# PET. ESI is AET / PET and is capped at 1.
extract_fig13 <- function(data_root, layers_root, out_dir) {
  flux_file <- file.path(data_root, "agri_drought_from_os22", "flux_esi_pipeline", "outputs", "tower_window_flux_esi.csv")
  flux      <- utils::read.csv(flux_file, stringsAsFactors = FALSE)
  flux      <- flux[flux$source == "ozflux_l3" & flux$window_days == 1 & flux$site_id %in% names(FIG12_SITES), ]
  flux      <- data.frame(site = flux$site_id, date = as.Date(flux$date), esi = pmin(flux$esi_raw, 1), aet = flux$aet_mm, pet = flux$pet_mm)
  for (column in c("esi", "aet", "pet")) {
    flux[[column]][!is.finite(flux[[column]])] <- NA
  }

  weekly <- lapply(names(FIG12_SITES), function(site) {
    daily             <- fig12_read_extracted(data_root, FIG12_SITES[[site]])
    daily$dsmadi_100m <- daily$smadi_100m
    merged            <- merge(
      fig12_weekly_medians(daily, c("smadi_5km", "dsmadi_100m")),
      fig12_weekly_medians(flux[flux$site == site, ], c("esi", "aet", "pet")),
      by  = "week_start",
      all = TRUE
    )
    in_period <- merged$week_start >= FIG13_PERIOD[1] & merged$week_start <= FIG13_PERIOD[2]
    data.frame(site = site, merged[in_period, ])
  })

  write_table(
    do.call(rbind, weekly),
    file.path(out_dir, "fig13_weekly_smadi_esi.csv"),
    digits = c(smadi_5km = 5, dsmadi_100m = 5, esi = 6, aet = 5, pet = 5)
  )
}

# ----------------------------------------------------------------------------
# Figs. 15 and 16: relative importance of the SMADI components
# ----------------------------------------------------------------------------

# Histogram counts of the relative importance at the 100 m pixels of each site
# tile: 30 equal bins between the extremes of the three components.
extract_fig15 <- function(data_root, layers_root, out_dir) {
  sites      <- fig08_read_sites(data_root)
  components <- c("rSMCI", "rTCI", "VCI_lag")
  n_bins     <- 30

  counts <- lapply(seq_len(nrow(sites)), function(site_index) {
    file_name  <- paste0(sites$sitename[site_index], "_rel_imp_taylor_100m.nc")
    layers     <- terra::rast(file.path(data_root, "agri_drought", "5_spatial_stats", "relative_imp_local_fast", "grafs_weekly", file_name))
    importance <- terra::values(layers, mat = TRUE)
    stopifnot(ncol(importance) == length(components))
    breaks     <- seq(min(importance, na.rm = TRUE), max(importance, na.rm = TRUE), length.out = n_bins + 1)

    site_counts <- lapply(seq_along(components), function(component_index) {
      histogram <- graphics::hist(importance[, component_index], breaks = breaks, plot = FALSE)
      data.frame(
        site      = sites$siteid[site_index],
        component = components[component_index],
        bin       = seq_len(n_bins),
        lower     = breaks[-(n_bins + 1)],
        upper     = breaks[-1],
        n_pixels  = histogram$counts
      )
    })
    do.call(rbind, site_counts)
  })

  write_table(do.call(rbind, counts), file.path(out_dir, "fig15_relative_importance_histograms.csv"), digits = c(lower = 6, upper = 6))
}

# Daily condition indices of the 12 towers on the days that enter the
# decomposition of Fig. 16.
extract_fig16 <- function(data_root, layers_root, out_dir) {
  sites <- fig08_read_sites(data_root)
  daily <- lapply(seq_len(nrow(sites)), function(site_index) {
    indices <- fig12_read_tower_indices(data_root, sites$sitename[site_index])

    # The original code left out every day on which one of these values was
    # missing or zero, including the VCI of the same day.
    used   <- indices[, c("rsmci", "rtci", "vci", "vci_ub", "vci_lag")]
    usable <- rowSums(is.na(used) | used == 0) == 0
    data.frame(site = sites$siteid[site_index], indices[usable, c("date", "rsmci", "rtci", "vci_lag")])
  })

  write_table(do.call(rbind, daily), file.path(out_dir, "fig16_tower_condition_indices.csv"))
}

# ----------------------------------------------------------------------------
# Figs. S5 and S6: scatterplots of LST and NDVI at the towers
# ----------------------------------------------------------------------------

# Daily values of the named columns at the 12 towers, on the days with all of
# them. The names of the argument columns become the names in the table.
figS05_read_pairs <- function(data_root, columns) {
  sites <- fig08_read_sites(data_root)
  pairs <- lapply(seq_len(nrow(sites)), function(site_index) {
    daily  <- fig12_read_extracted(data_root, sites$sitename[site_index])
    values <- stats::setNames(daily[columns], names(columns))
    table  <- data.frame(site = sites$siteid[site_index], date = daily$date, values)
    table[stats::complete.cases(table), ]
  })
  do.call(rbind, pairs)
}

# In situ, Himawari and ubESTARFM LST; the figure script removes outliers.
extract_figS05 <- function(data_root, layers_root, out_dir) {
  columns <- c(lst_in_situ = "lst_in_situ", lst_himawari = "lst_h8", lst_ubestarfm = "lst_100m")
  write_table(figS05_read_pairs(data_root, columns), file.path(out_dir, "figS05_daily_lst.csv"))
}

# MCD43A4, ESTARFM and ubESTARFM NDVI; the figure script removes outliers.
extract_figS06 <- function(data_root, layers_root, out_dir) {
  columns <- c(ndvi_mcd43a4 = "ndvi_nbar", ndvi_estarfm = "ndvi_100m", ndvi_ubestarfm = "ndvi_ub_100m")
  write_table(figS05_read_pairs(data_root, columns), file.path(out_dir, "figS06_daily_ndvi.csv"))
}

# ----------------------------------------------------------------------------
# Figs. S7 and S8: MODIS and VIIRS NDVI at the towers
# ----------------------------------------------------------------------------

# Date-matched daily NDVI of MCD43A4 (MODIS) and VNP43IA4 (VIIRS), 2016-2023.
figS07_read_daily <- function(data_root) {
  input_file <- file.path(data_root, "agri_drought_from_os22", "2_viirs_ndvi_nbar", "comparison", "tower_daily_modis_viirs.csv")
  daily      <- utils::read.csv(input_file, stringsAsFactors = FALSE)
  matched    <- is.finite(daily$modis_ndvi) & is.finite(daily$viirs_ndvi) & is.finite(daily$delta_ndvi)
  daily[matched, ]
}

# All matched pairs of the 12 towers; the figure script removes outliers.
extract_figS07 <- function(data_root, layers_root, out_dir) {
  daily <- figS07_read_daily(data_root)
  pairs <- data.frame(site = daily$siteid, date = daily$date, ndvi_mcd43a4 = daily$modis_ndvi, ndvi_vnp43ia4 = daily$viirs_ndvi)
  write_table(pairs, file.path(out_dir, "figS07_daily_modis_viirs_ndvi.csv"), digits = c(ndvi_mcd43a4 = 6, ndvi_vnp43ia4 = 6))
}

# Daily difference MCD43A4 minus VNP43IA4 at the four towers of Fig. 12.
extract_figS08 <- function(data_root, layers_root, out_dir) {
  daily       <- figS07_read_daily(data_root)
  daily       <- daily[daily$siteid %in% names(FIG12_SITES), ]
  differences <- data.frame(site = daily$siteid, date = daily$date, ndvi_difference = daily$delta_ndvi)
  write_table(differences, file.path(out_dir, "figS08_daily_modis_minus_viirs_ndvi.csv"), digits = c(ndvi_difference = 6))
}
