#!/usr/bin/env Rscript
# Script: step6.3_compare_input_stacks.R
# Objective: Rebuild moderate-resolution SMADI at the 12 OzFlux towers with the input stack of the northern-hemisphere sites (SMAP L4, MOD21A1D, MCD43A4) and compare it with the Australian input stack.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-04
# Inputs: <store>/9_revision2/gee_points/{smapl4,mod21a1d,mcd43a4}_points.csv (step 1.7); <store>/9_revision2/configs/<sitename>_daily.csv (step 7.1).
# Outputs: <store>/9_revision2/tables/input_stack_sensitivity.csv
# Usage: Rscript scripts/analysis/step6.3_compare_input_stacks.R
# Dependencies: base R; functions/r2_common.R

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

# Shared settings and functions.
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "functions", "r2_common.R"))

# Point series from Earth Engine and the site configurations.
config_dir <- file.path(R2_DIR, "configs")
gee_dir    <- file.path(R2_DIR, "gee_points")

smap <- read.csv(file.path(gee_dir, "smapl4_points.csv"))
lst  <- read.csv(file.path(gee_dir, "mod21a1d_points.csv"))
ndvi <- read.csv(file.path(gee_dir, "mcd43a4_points.csv"))

# Times of each record and NDVI from the nadir-adjusted reflectance.
smap$time <- as.POSIXct(substr(smap$time_utc, 1, 19), tz = "UTC")
lst$date  <- as.Date(substr(lst$time_utc, 1, 10))
ndvi$date <- as.Date(substr(ndvi$time_utc, 1, 10))
ndvi$ndvi <- with(ndvi, (Nadir_Reflectance_Band2 - Nadir_Reflectance_Band1) / (Nadir_Reflectance_Band2 + Nadir_Reflectance_Band1))
ndvi$ndvi[!is.finite(ndvi$ndvi) | ndvi$ndvi < -0.2 | ndvi$ndvi > 1] <- NA

# The Earth Engine MOD21A1D collection stores LST in kelvin.
lst$lst <- lst$LST_1KM
lst$lst[!is.finite(lst$lst) | lst$lst < 240] <- NA

# Build the alternative index at each site and compare its weekly medians.
all_dates <- seq(STUDY_START, as.Date("2024-01-14"), by = "day")
rows <- list()

for (i in seq_len(nrow(SITE_TABLE))) {
  sitename <- SITE_TABLE$sitename[i]
  siteid   <- SITE_TABLE$siteid[i]
  lon      <- SITE_TABLE$lon[i]

  # SMAP L4 3-hourly window whose midpoint is nearest 10:00 local solar time.
  target_utc_hour <- 10 - lon / 15
  s <- smap[smap$siteid == siteid, ]
  s_hour <- as.integer(format(s$time, "%H"))
  use_previous_evening <- abs(target_utc_hour - (-1.5)) < abs(target_utc_hour - 1.5)
  if (use_previous_evening) {
    s <- s[s_hour %in% c(21, 22), ]
    s$local_date <- as.Date(s$time) + 1
  } else {
    s <- s[s_hour %in% c(0, 1), ]
    s$local_date <- as.Date(s$time)
  }
  sm_series   <- s$sm_surface[match(all_dates, s$local_date)]
  l           <- lst[lst$siteid == siteid, ]
  lst_series  <- l$lst[match(all_dates, l$date)]
  n           <- ndvi[ndvi$siteid == siteid, ]
  ndvi_series <- n$ndvi[match(all_dates, n$date)]

  # Condition indices and index of the alternative stack.
  rsmci <- condition_index(sm_series, all_dates, monthly_bounds(sm_series, all_dates), reverse = TRUE)
  rtci  <- condition_index(lst_series, all_dates, monthly_bounds(lst_series, all_dates))
  vci   <- condition_index(ndvi_series, all_dates, monthly_bounds(ndvi_series, all_dates))
  alt   <- data.frame(date = all_dates, alt_stack = smadi_index(rsmci, rtci, vci),
    alt_rsmci = rsmci, alt_rtci = rtci, alt_vcilag = lead_series(vci, VCI_LAG))

  d <- read.csv(file.path(config_dir, paste0(sitename, "_daily.csv")))
  d$date <- as.Date(d$date)
  m <- merge(d, alt, by = "date", all.x = TRUE)
  cols <- c("alt_stack", "alt_rsmci", "alt_rtci", "alt_vcilag", "cfg_A_5km_smap", "cfg_C2_native_smap",
    "cfg_F_100m_grafs", "rsmci_5km", "rtci_5km", "vcilag_5km", "esi_tower")
  w <- weekly_table(m, cols)

  # Weekly correlation with the Australian stack and, on shared weeks, with tower ESI.
  pair_r <- function(a, b) {
    ok <- is.finite(w[[a]]) & is.finite(w[[b]])
    if (sum(ok) < 20) {
      NA_real_
    } else {
      round(cor(w[[a]][ok], w[[b]][ok]), 3)
    }
  }
  shared <- complete.cases(w[, c("alt_stack", "cfg_A_5km_smap", "esi_tower")])
  rows[[i]] <- data.frame(
    siteid = siteid,
    n_weeks = sum(is.finite(w$alt_stack) & is.finite(w$cfg_A_5km_smap)),
    r_index_vs_5km = pair_r("alt_stack", "cfg_A_5km_smap"),
    r_index_vs_native = pair_r("alt_stack", "cfg_C2_native_smap"),
    r_rsmci = pair_r("alt_rsmci", "rsmci_5km"),
    r_rtci = pair_r("alt_rtci", "rtci_5km"),
    r_vcilag = pair_r("alt_vcilag", "vcilag_5km"),
    n_weeks_esi = sum(shared),
    rho_esi_alt_stack = if (sum(shared) >= 20) {
      round(spearman(w$alt_stack[shared], w$esi_tower[shared]), 3)
    } else {
      NA
    },
    rho_esi_aus_stack = if (sum(shared) >= 20) {
      round(spearman(w$cfg_A_5km_smap[shared], w$esi_tower[shared]), 3)
    } else {
      NA
    }
  )
}

# Write and show the result.
out <- do.call(rbind, rows)
write.csv(out, file.path(TABLE_DIR, "input_stack_sensitivity.csv"), row.names = FALSE)
print(out)
