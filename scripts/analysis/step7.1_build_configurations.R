#!/usr/bin/env Rscript
# Script: step7.1_build_configurations.R
# Objective: Build daily and weekly SMADI series at each tower pixel for controlled input and spatial support configurations, and check them against the continental and tile products.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-04
# Inputs: <store>/9_revision2/tower_series/*_daily_pixel_series.csv (step 1.5) and *_tower_daily.csv (step 1.6).
# Outputs: <store>/9_revision2/configs/<sitename>_daily.csv and <sitename>_weekly.csv; <store>/9_revision2/tables/configuration_verification.csv
# Usage: Rscript scripts/analysis/step7.1_build_configurations.R
# Dependencies: base R; functions/r2_common.R

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

# Shared settings and functions.
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "functions", "r2_common.R"))

# Output folders.
config_dir <- file.path(R2_DIR, "configs")
dir.create(config_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

# Longest gap between clear Landsat acquisitions that is filled by interpolation.
MAX_NDVI_GAP_DAYS <- 48

# Linear interpolation of a sparse daily series, limited to gaps of a maximum length.
interpolate_limited <- function(x, dates, max_gap) {
  ok <- which(is.finite(x))
  if (length(ok) < 2) {
    return(x)
  }
  filled <- approx(as.numeric(dates[ok]), x[ok], xout = as.numeric(dates), rule = 1)$y
  prev_obs <- ok[findInterval(seq_along(x), ok, all.inside = FALSE)]
  prev_obs[findInterval(seq_along(x), ok) == 0] <- NA
  next_pos <- findInterval(seq_along(x), ok) + 1
  next_pos[next_pos > length(ok)] <- NA
  next_obs <- ok[next_pos]
  exact    <- seq_along(x) %in% ok
  gap      <- as.numeric(dates[next_obs] - dates[prev_obs])
  filled[!exact & (is.na(gap) | gap > max_gap)] <- NA
  filled
}

# Build every configuration at each site.
verify_rows <- list()

for (i in seq_len(nrow(SITE_TABLE))) {
  sitename <- SITE_TABLE$sitename[i]
  siteid   <- SITE_TABLE$siteid[i]
  cat("Building configurations for", sitename, "\n")
  d     <- load_site(sitename)
  dates <- d$date

  # Condition indices recomputed from raw series so that spatial support and input source can be
  # varied.
  rsmci_g1  <- condition_index(d$sm_grafs_1km, dates, monthly_bounds(d$sm_grafs_1km, dates), reverse = TRUE)
  rsmci_g5  <- condition_index(d$sm_grafs_5km, dates, monthly_bounds(d$sm_grafs_5km, dates), reverse = TRUE)
  rtci_f1   <- condition_index(d$lst_fused_w1, dates, monthly_bounds(d$lst_fused_w1, dates))
  rtci_f11  <- condition_index(d$lst_fused_w11, dates, monthly_bounds(d$lst_fused_w11, dates))
  rtci_f51  <- condition_index(d$lst_fused_w51, dates, monthly_bounds(d$lst_fused_w51, dates))
  vci_f1    <- condition_index(d$ndvi_fused_w1, dates, monthly_bounds(d$ndvi_fused_w1, dates))
  vci_f11   <- condition_index(d$ndvi_fused_w11, dates, monthly_bounds(d$ndvi_fused_w11, dates))
  vci_f51   <- condition_index(d$ndvi_fused_w51, dates, monthly_bounds(d$ndvi_fused_w51, dates))

  # Landsat-only baseline: clear-day LST and NDVI with Landsat-only bounds. NDVI is interpolated in
  # time between clear acquisitions so that the 14-day vegetation lag can be applied without fusion.
  ndvi_ls_interp <- interpolate_limited(d$ndvi_landsat, dates, MAX_NDVI_GAP_DAYS)
  rtci_ls <- condition_index(d$lst_landsat, dates, monthly_bounds(d$lst_landsat, dates))
  vci_ls  <- condition_index(ndvi_ls_interp, dates, monthly_bounds(d$ndvi_landsat, dates))

  out <- data.frame(date = dates)

  # Components of the 5 km index, the 100 m index and the tower reference.
  out$rsmci_5km   <- d$rsmci_smap_5km
  out$rtci_5km    <- d$rtci_him_5km
  out$vcilag_5km  <- lead_series(d$vci_mod_5km, VCI_LAG)
  out$rsmci_100m  <- d$rsmci_grafs_w1
  out$rtci_100m   <- d$rtci_fused_w1
  out$vcilag_100m <- lead_series(d$vci_fused_w1, VCI_LAG)
  out$rsmci_tower <- d$rsmci_tower
  out$rtci_tower  <- d$rtci_tower
  out$vcilag_tower_shared <- lead_series(d$vci_tower_shared, VCI_LAG)

  # Components of the alternative configurations (for the common soil moisture decomposition).
  out$rsmci_grafs5km   <- rsmci_g5
  out$rsmci_grafs1km   <- rsmci_g1
  out$rsmci_smap100m   <- d$rsmci_smap_100m
  out$rtci_fused5km    <- rtci_f51
  out$vcilag_fused5km  <- lead_series(vci_f51, VCI_LAG)
  out$rtci_fused1km    <- rtci_f11
  out$vcilag_fused1km  <- lead_series(vci_f11, VCI_LAG)
  out$rtci_him2km      <- d$rtci_him_2km
  out$vcilag_mod500m   <- lead_series(d$vci_mod_500m, VCI_LAG)

  # Controlled configurations: A is the 5 km index, F the 100 m index and H the Landsat-only index;
  # the others change one or two choices.
  out$cfg_A_5km_smap       <- smadi_index(d$rsmci_smap_5km, d$rtci_him_5km, d$vci_mod_5km)
  out$cfg_B_5km_grafs      <- smadi_index(rsmci_g5, d$rtci_him_5km, d$vci_mod_5km)
  out$cfg_C_native_grafs   <- smadi_index(rsmci_g1, d$rtci_him_2km, d$vci_mod_500m)
  out$cfg_C2_native_smap   <- smadi_index(d$rsmci_smap_10km, d$rtci_him_2km, d$vci_mod_500m)
  out$cfg_D_fused5km_grafs <- smadi_index(rsmci_g5, rtci_f51, vci_f51)
  out$cfg_E_fused1km_grafs <- smadi_index(rsmci_g1, rtci_f11, vci_f11)
  out$cfg_F_100m_grafs     <- smadi_index(d$rsmci_grafs_w1, d$rtci_fused_w1, d$vci_fused_w1)
  out$cfg_G_100m_smap      <- smadi_index(d$rsmci_smap_100m, d$rtci_fused_w1, d$vci_fused_w1)
  out$cfg_H_landsat_grafs  <- smadi_index(d$rsmci_grafs_w1, rtci_ls, vci_ls)

  # Variants of the 100 m index with a different vegetation offset (for the lead-lag test).
  out$dsmadi_lag0     <- smadi_index(d$rsmci_grafs_w1, d$rtci_fused_w1, d$vci_fused_w1, lag_days = 0)
  out$dsmadi_lagminus <- smadi_index(d$rsmci_grafs_w1, d$rtci_fused_w1, d$vci_fused_w1, lag_days = -VCI_LAG)

  # Indices without the vegetation term (soil moisture and thermal terms only).
  partial <- function(a, b) {
    p <- log(a * b + 1, base = LOG_BASE)
    p[!is.finite(p)] <- NA
    p
  }
  out$partial_5km   <- partial(d$rsmci_smap_5km, d$rtci_him_5km)
  out$partial_100m  <- partial(d$rsmci_grafs_w1, d$rtci_fused_w1)
  out$partial_tower <- partial(d$rsmci_tower, d$rtci_tower)
  out$smadi_tower   <- smadi_index(d$rsmci_tower, d$rtci_tower, d$vci_tower_shared)

  # Index values of the mapped products and tower references.
  out$smadi_5km_pub  <- d$smadi_5km_pub
  out$smadi_100m_pub <- d$smadi_100m_pub
  out$esi_tower      <- pmin(d$esi_raw, 1)
  out$esi_tower_raw  <- d$esi_raw
  out$aet_mm         <- d$aet_mm
  out$pet_mm         <- d$pet_mm
  out$sm_surface     <- d$sm_surface
  out$sm_root        <- d$sm_root
  out$sm_toi         <- d$sm_toi
  out$lst_toi        <- d$lst_toi
  out$precip_mm      <- d$precip_mm
  out$esi_eco        <- d$esi_eco_w3
  out$esi_eco_5km    <- d$esi_eco_w51
  out$sm_grafs_1km   <- d$sm_grafs_1km
  out$lst_fused      <- d$lst_fused_w1
  out$ndvi_fused     <- d$ndvi_fused_w1
  out$lst_landsat    <- d$lst_landsat
  out$ndvi_landsat   <- d$ndvi_landsat

  # Keep the study period and write the daily and weekly tables.
  out <- out[out$date >= STUDY_START & out$date <= STUDY_END, ]
  num_cols <- setdiff(names(out), "date")
  out[num_cols] <- lapply(out[num_cols], function(x) round(x, 4))
  write.csv(out, file.path(config_dir, paste0(sitename, "_daily.csv")), row.names = FALSE)

  weekly <- weekly_table(out, num_cols)
  weekly[num_cols] <- lapply(weekly[num_cols], function(x) round(x, 4))
  write.csv(weekly, file.path(config_dir, paste0(sitename, "_weekly.csv")), row.names = FALSE)

  # Check the rebuilt indices against the mapped products: number of days, correlation and mean
  # absolute difference.
  in_study <- d$date >= STUDY_START & d$date <= STUDY_END
  check <- function(x, y) {
    ok <- is.finite(x) & is.finite(y) & in_study
    if (sum(ok) < 10) {
      return(c(n = sum(ok), r = NA_real_, mad = NA_real_))
    }
    c(n = sum(ok), r = cor(x[ok], y[ok]), mad = mean(abs(x[ok] - y[ok])))
  }
  a_check   <- check(smadi_index(d$rsmci_smap_5km, d$rtci_him_5km, d$vci_mod_5km), d$smadi_5km_pub)
  f_check   <- check(smadi_index(d$rsmci_grafs_w1, d$rtci_fused_w1, d$vci_fused_w1), d$smadi_100m_pub)
  tci_check <- check(rtci_f1, d$rtci_fused_w1)
  vci_check <- check(vci_f1, d$vci_fused_w1)
  sm_check  <- check(rsmci_g1, d$rsmci_grafs_w1)
  verify_rows[[i]] <- data.frame(
    siteid = siteid,
    n_5km = a_check[["n"]], r_5km = round(a_check[["r"]], 4), mad_5km = round(a_check[["mad"]], 4),
    n_100m = f_check[["n"]], r_100m = round(f_check[["r"]], 4), mad_100m = round(f_check[["mad"]], 4),
    r_rtci = round(tci_check[["r"]], 4), mad_rtci = round(tci_check[["mad"]], 4),
    r_vci = round(vci_check[["r"]], 4), mad_vci = round(vci_check[["mad"]], 4),
    r_rsmci = round(sm_check[["r"]], 4), mad_rsmci = round(sm_check[["mad"]], 4),
    n_landsat_lst = sum(is.finite(d$lst_landsat) & in_study),
    n_landsat_index = sum(is.finite(out$cfg_H_landsat_grafs)),
    n_esi_days = sum(is.finite(out$esi_tower)),
    esi_first = as.character(min(out$date[is.finite(out$esi_tower)])),
    esi_last = as.character(max(out$date[is.finite(out$esi_tower)]))
  )
}

# Write and show the checks.
verify_df <- do.call(rbind, verify_rows)
write.csv(verify_df, file.path(TABLE_DIR, "configuration_verification.csv"), row.names = FALSE)
print(verify_df)
