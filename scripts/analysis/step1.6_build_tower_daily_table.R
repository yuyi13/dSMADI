#!/usr/bin/env Rscript
# Script: step1.6_build_tower_daily_table.R
# Objective: Build a daily table for each of the 12 OzFlux towers with ESI, actual and potential ET, surface and root-zone soil moisture, precipitation and the tower condition indices.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-25
# Inputs: OzFlux Level 3 NetCDF files; tower ESI table tower_window_flux_esi.csv (pipeline/fluxnet/); <store>/4_smadi_extracted/in_situ/{extracted,ci}/*.csv (steps 1.3 and 1.5); site table.
# Outputs: <store>/9_revision2/tower_series/<sitename>_tower_daily.csv and <store>/9_revision2/tables/tower_soil_moisture_sensors.csv
# Usage: Rscript scripts/analysis/step1.6_build_tower_daily_table.R
# Dependencies: R package ncdf4

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

suppressPackageStartupMessages(library(ncdf4))

# Input and output folders and the site table.
base_dir <- "/scratch/dt1/yy4778/agri_drought"
l3_dir   <- "/g/data/yx97/FLUXNET/OzFlux/L3"
esi_path <- "/scratch/dt1/yy4778/agri_drought_from_os22/flux_esi_pipeline/outputs/tower_window_flux_esi.csv"
out_dir  <- file.path(base_dir, "9_revision2", "tower_series")
tab_dir  <- file.path(base_dir, "9_revision2", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

site_df <- read.csv(file.path(base_dir, "code", "analytic_scripts", "0_study_sites.csv"))

# Root-zone sensors are those installed between 20 and 100 cm depth. A daily value needs 80 per cent
# of its sub-daily records.
ROOT_MIN_CM <- 20
ROOT_MAX_CM <- 100
MIN_VALID_FRACTION <- 0.8

# Installation depth (cm) from the name of an OzFlux soil moisture variable.
sensor_depth_cm <- function(var_name) {
  if (grepl("^Sws_[0-9]+p[0-9]+m", var_name)) {
    metres <- sub("^Sws_([0-9]+)p([0-9]+)m.*$", "\\1.\\2", var_name)
    return(as.numeric(metres) * 100)
  }
  if (grepl("^Sws_[0-9]+cm", var_name)) {
    return(as.numeric(sub("^Sws_([0-9]+)cm.*$", "\\1", var_name)))
  }
  if (grepl("^Sws_[0-9]{3}_[NS]_Avg$", var_name)) {
    return(as.numeric(sub("^Sws_([0-9]{3})_.*$", "\\1", var_name)))
  }
  NA_real_
}

# Read one variable and set fill values and implausible values to missing.
read_sm <- function(nc, var_name) {
  if (!(var_name %in% names(nc$var))) {
    return(rep(NA_real_, nc$dim$time$len))
  }
  x <- as.numeric(ncvar_get(nc, var_name))
  x[!is.finite(x) | x < 0 | x > 1] <- NA
  x
}

# Daily mean that requires a minimum fraction of valid sub-daily records.
daily_mean <- function(x, day_id, expected_per_day) {
  valid_n <- tapply(!is.na(x), day_id, sum)
  mean_x  <- tapply(x, day_id, function(v) if (all(is.na(v))) {
    NA_real_
  } else {
    mean(v, na.rm = TRUE)
  })
  mean_x[valid_n < MIN_VALID_FRACTION * expected_per_day] <- NA
  mean_x
}

# Daily surface and root-zone soil moisture and precipitation from the Level 3 files of one site.
read_site_l3 <- function(sitename) {
  files <- file.path(l3_dir, paste0(sitename, "_L3.nc"))
  if (!file.exists(files)) {
    files <- list.files(file.path(l3_dir, sitename), pattern = "_L3.nc$", full.names = TRUE)
  }
  pieces  <- vector("list", length(files))
  sensors <- NULL
  for (f in seq_along(files)) {
    nc        <- nc_open(files[f])
    var_names <- names(nc$var)
    time_days <- as.numeric(ncvar_get(nc, "time"))
    step_days <- median(diff(time_days), na.rm = TRUE)
    per_day   <- round(1 / step_days)
    day_id    <- floor(time_days + 1e-6)

    sm_surface <- read_sm(nc, "Sws")
    depth_all  <- vapply(var_names, sensor_depth_cm, numeric(1))
    root_vars  <- var_names[!is.na(depth_all) & depth_all >= ROOT_MIN_CM & depth_all <= ROOT_MAX_CM & !grepl("QCFlag", var_names)]
    if (length(root_vars) > 0) {
      root_mat <- vapply(root_vars, function(v) read_sm(nc, v), numeric(length(time_days)))
      sm_root  <- rowMeans(root_mat, na.rm = TRUE)
      sm_root[!is.finite(sm_root)] <- NA
    } else {
      sm_root <- rep(NA_real_, length(time_days))
    }
    precip <- if ("Precip" %in% var_names) {
      as.numeric(ncvar_get(nc, "Precip"))
    } else {
      rep(NA_real_, length(time_days))
    }
    precip[!is.finite(precip) | precip < 0 | precip > 200] <- NA
    nc_close(nc)

    day_levels <- sort(unique(day_id))
    pieces[[f]] <- data.frame(
      date       = as.Date("1800-01-01") + day_levels,
      sm_surface = as.numeric(daily_mean(sm_surface, day_id, per_day)[as.character(day_levels)]),
      sm_root    = as.numeric(daily_mean(sm_root, day_id, per_day)[as.character(day_levels)]),
      precip_mm  = as.numeric(tapply(precip, day_id, function(v) if (all(is.na(v))) {
        NA_real_
      } else {
        sum(v, na.rm = TRUE)
      })[as.character(day_levels)])
    )
    sensors <- unique(c(sensors, root_vars))
  }
  list(daily = do.call(rbind, pieces), root_vars = sensors)
}

# Daily and 7-day tower ESI derived from the OzFlux energy fluxes.
esi_all <- read.csv(esi_path)
esi_all <- esi_all[esi_all$source == "ozflux_l3", ]
esi_all$date <- as.Date(esi_all$date)

sensor_rows <- vector("list", nrow(site_df))

# Assemble the table of each site on a complete daily sequence.
for (i in seq_len(nrow(site_df))) {
  sitename <- site_df$sitename[i]
  siteid   <- site_df$siteid[i]
  cat("Processing", sitename, "\n")

  l3       <- read_site_l3(sitename)
  tower_df <- l3$daily
  tower_df <- tower_df[tower_df$date >= as.Date("2016-01-01") & tower_df$date <= as.Date("2024-01-14"), ]

  esi_1d <- esi_all[esi_all$site_id == siteid & esi_all$window_days == 1, c("date", "aet_mm", "pet_mm", "esi_raw")]
  esi_7d <- esi_all[esi_all$site_id == siteid & esi_all$window_days == 7, c("date", "esi_raw")]
  names(esi_7d)[2] <- "esi_raw_7d"

  # Tower values at the Himawari time of interest (about 10:00 local solar time) and the tower
  # condition indices.
  toi_df  <- read.csv(file.path(base_dir, "4_smadi_extracted", "in_situ", "extracted", paste0(sitename, "_extracted_data.csv")))
  ci_df   <- read.csv(file.path(base_dir, "4_smadi_extracted", "in_situ", "ci", paste0(sitename, "_ci_in_situ.csv")))
  toi_out <- data.frame(
    date             = as.Date(substr(toi_df$time_utc, 1, 10)),
    sm_toi           = toi_df$sm_in_situ,
    lst_toi          = toi_df$lst_in_situ,
    lst_h8           = toi_df$lst_h8,
    ndvi_nbar        = toi_df$ndvi_nbar,
    smadi_5km_pub    = toi_df$smadi_5km,
    smadi_100m_pub   = toi_df$smadi_100m,
    rsmci_tower      = ci_df$rsmci,
    rtci_tower       = ci_df$rtci,
    vci_tower_shared = ci_df$vci_ub
  )
  toi_out[toi_out == -9999] <- NA

  all_dates <- data.frame(date = seq(as.Date("2016-01-01"), as.Date("2024-01-14"), by = "day"))
  merged    <- merge(all_dates, tower_df, by = "date", all.x = TRUE)
  merged    <- merge(merged, esi_1d, by = "date", all.x = TRUE)
  merged    <- merge(merged, esi_7d, by = "date", all.x = TRUE)
  merged    <- merge(merged, toi_out, by = "date", all.x = TRUE)
  merged    <- merged[order(merged$date), ]

  # Round and write.
  num_cols <- setdiff(names(merged), "date")
  merged[num_cols] <- lapply(merged[num_cols], function(x) round(as.numeric(x), 4))
  write.csv(merged, file.path(out_dir, paste0(sitename, "_tower_daily.csv")), row.names = FALSE)

  sensor_rows[[i]] <- data.frame(
    sitename     = sitename,
    siteid       = siteid,
    root_sensors = paste(l3$root_vars, collapse = ";"),
    n_esi_days   = sum(is.finite(merged$esi_raw)),
    n_root_days  = sum(is.finite(merged$sm_root)),
    n_surf_days  = sum(is.finite(merged$sm_surface))
  )
}

# Record which root-zone sensors were used and how many days each variable has.
write.csv(do.call(rbind, sensor_rows), file.path(tab_dir, "tower_soil_moisture_sensors.csv"), row.names = FALSE)
cat("Done\n")
