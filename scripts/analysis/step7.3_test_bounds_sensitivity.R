#!/usr/bin/env Rscript
# Script: step7.3_test_bounds_sensitivity.R
# Objective: Quantify the sensitivity of the 100 m dSMADI at the tower pixels to the period used for the 2.5th and 97.5th percentile bounds, including a comparison with 2001-2023 records.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-04
# Inputs: <store>/9_revision2/configs/<sitename>_daily.csv (step 7.1); <store>/9_revision2/gee_points/{mcd43a4,mod11a1,era5land}_points.csv (step 1.7).
# Outputs: <store>/9_revision2/tables/{bounds_sensitivity,bounds_sensitivity_summary,bounds_long_record,bounds_weekly_examples}.csv
# Usage: Rscript scripts/analysis/step7.3_test_bounds_sensitivity.R
# Dependencies: base R; functions/r2_common.R

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

# Shared settings and functions.
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "functions", "r2_common.R"))

# Input folders.
config_dir <- file.path(R2_DIR, "configs")
gee_dir    <- file.path(R2_DIR, "gee_points")

# Class limits of the logarithmic index that correspond to raw SMADI values of 1, 2, 3 and 4.
CLASS_BREAKS <- c(-Inf, log(c(2, 3, 4, 5), base = LOG_BASE), Inf)

drought_class <- function(x) {
  as.integer(cut(x, breaks = CLASS_BREAKS, labels = FALSE))
}

# Build the weekly index from raw daily inputs with bounds taken from a given set of reference
# dates.
index_for_reference <- function(dates, sm, lst, ndvi, ref_idx) {
  b_sm   <- monthly_bounds(sm, dates, ref_idx)
  b_lst  <- monthly_bounds(lst, dates, ref_idx)
  b_ndvi <- monthly_bounds(ndvi, dates, ref_idx)
  rsmci  <- condition_index(sm, dates, b_sm, reverse = TRUE)
  rtci   <- condition_index(lst, dates, b_lst)
  vci    <- condition_index(ndvi, dates, b_ndvi)
  daily  <- smadi_index(rsmci, rtci, vci)
  week_id <- week_floor(dates)
  weekly  <- tapply(daily, week_id, median_na)
  list(weekly = as.numeric(weekly), weeks = as.Date(names(weekly)), bounds = list(sm = b_sm, lst = b_lst, ndvi = b_ndvi))
}

# Mean absolute shift of the bounds, as a fraction of the reference range.
bound_shift <- function(test, ref) {
  ref_range <- ref[, "high"] - ref[, "low"]
  mean(c(abs(test[, "low"] - ref[, "low"]) / ref_range, abs(test[, "high"] - ref[, "high"]) / ref_range), na.rm = TRUE)
}

# Agreement of a weekly series with the reference: correlation, differences, drought class and
# correlation with ESI.
compare_series <- function(test, ref, weeks, esi = NULL) {
  ok <- is.finite(test) & is.finite(ref)
  drought_period <- weeks >= as.Date("2019-01-01") & weeks <= as.Date("2020-12-31")
  c(
    n          = sum(ok),
    r          = cor(test[ok], ref[ok]),
    mad        = mean(abs(test[ok] - ref[ok])),
    bias       = mean(test[ok] - ref[ok]),
    max_abs    = max(abs(test[ok] - ref[ok])),
    mad_2019_2020 = mean(abs(test[ok & drought_period] - ref[ok & drought_period])),
    class_same = mean(drought_class(test[ok]) == drought_class(ref[ok])),
    class_within_one = mean(abs(drought_class(test[ok]) - drought_class(ref[ok])) <= 1),
    rho_esi    = if (is.null(esi)) {
      NA_real_
    } else {
      spearman(test, esi)
    }
  )
}

# Test each alternative reference period at each site.
rows     <- list()
examples <- list()

for (i in seq_len(nrow(SITE_TABLE))) {
  sitename <- SITE_TABLE$sitename[i]
  siteid   <- SITE_TABLE$siteid[i]
  d <- read.csv(file.path(config_dir, paste0(sitename, "_daily.csv")))
  d$date <- as.Date(d$date)
  dates  <- d$date
  years  <- as.integer(format(dates, "%Y"))

  esi_week <- as.numeric(tapply(d$esi_tower, week_floor(dates), median_na))
  ref      <- index_for_reference(dates, d$sm_grafs_1km, d$lst_fused, d$ndvi_fused, rep(TRUE, length(dates)))

  # Without the drought years 2019 and 2020, each half of the record, and each single year left out.
  variants <- list(excl_2019_2020 = !(years %in% c(2019, 2020)),
    first_half_2016_2019 = years <= 2019,
    second_half_2020_2023 = years >= 2020)
  for (y in 2016:2023) {
    variants[[paste0("leave_out_", y)]] <- years != y
  }

  ref_stats <- compare_series(ref$weekly, ref$weekly, ref$weeks, esi_week)
  rows[[length(rows) + 1]] <- data.frame(siteid = siteid, variant = "reference_2016_2023", t(round(ref_stats, 4)),
    shift_sm = 0, shift_lst = 0, shift_ndvi = 0)
  example_df <- data.frame(siteid = siteid, week = ref$weeks, reference = round(ref$weekly, 4))

  for (variant_name in names(variants)) {
    test  <- index_for_reference(dates, d$sm_grafs_1km, d$lst_fused, d$ndvi_fused, variants[[variant_name]])
    stats <- compare_series(test$weekly, ref$weekly, ref$weeks, esi_week)
    rows[[length(rows) + 1]] <- data.frame(
      siteid = siteid, variant = variant_name, t(round(stats, 4)),
      shift_sm   = round(bound_shift(test$bounds$sm, ref$bounds$sm), 4),
      shift_lst  = round(bound_shift(test$bounds$lst, ref$bounds$lst), 4),
      shift_ndvi = round(bound_shift(test$bounds$ndvi, ref$bounds$ndvi), 4)
    )
    if (variant_name %in% c("excl_2019_2020", "first_half_2016_2019", "second_half_2020_2023")) {
      example_df[[variant_name]] <- round(test$weekly, 4)
    }
  }
  examples[[i]] <- example_df
}

# Write the site results.
sens_df <- do.call(rbind, rows)
write.csv(sens_df, file.path(TABLE_DIR, "bounds_sensitivity.csv"), row.names = FALSE)
write.csv(do.call(rbind, examples), file.path(TABLE_DIR, "bounds_weekly_examples.csv"), row.names = FALSE)

# Summary across sites for each variant group.
sens_df$group <- ifelse(grepl("^leave_out", sens_df$variant), "leave_one_year_out", sens_df$variant)
summary_rows <- lapply(split(sens_df, sens_df$group), function(g) {
  data.frame(
    group = g$group[1], n_cases = nrow(g),
    r_median = round(median(g$r), 3), r_min = round(min(g$r), 3),
    mad_median = round(median(g$mad), 3), mad_max = round(max(g$mad), 3),
    mad_2019_2020_median = round(median(g$mad_2019_2020, na.rm = TRUE), 3),
    class_same_median = round(median(g$class_same), 3), class_same_min = round(min(g$class_same), 3),
    class_within_one_min = round(min(g$class_within_one), 3),
    shift_sm_median = round(median(g$shift_sm), 3), shift_lst_median = round(median(g$shift_lst), 3),
    shift_ndvi_median = round(median(g$shift_ndvi), 3)
  )
})
write.csv(do.call(rbind, summary_rows), file.path(TABLE_DIR, "bounds_sensitivity_summary.csv"), row.names = FALSE)

# ---- Long-record comparison: 2016-2023 bounds against 2001-2023 bounds ----
long_files <- file.path(gee_dir, c("mcd43a4_points.csv", "mod11a1_points.csv", "era5land_points.csv"))
if (all(file.exists(long_files))) {
  ndvi_df <- read.csv(long_files[1])
  lst_df  <- read.csv(long_files[2])
  sm_df   <- read.csv(long_files[3])
  ndvi_df$date <- as.Date(substr(ndvi_df$time_utc, 1, 10))
  lst_df$date  <- as.Date(substr(lst_df$time_utc, 1, 10))
  sm_df$date   <- as.Date(substr(sm_df$time_utc, 1, 10))
  red <- ndvi_df$Nadir_Reflectance_Band1
  nir <- ndvi_df$Nadir_Reflectance_Band2
  ndvi_df$ndvi <- (nir - red) / (nir + red)
  ndvi_df$ndvi[!is.finite(ndvi_df$ndvi) | ndvi_df$ndvi < -0.2 | ndvi_df$ndvi > 1] <- NA
  lst_df$lst <- lst_df$LST_Day_1km * 0.02
  lst_df$lst[!is.finite(lst_df$lst) | lst_df$lst < 240] <- NA
  sm_df$sm <- sm_df$volumetric_soil_water_layer_1

  all_dates  <- seq(as.Date("2001-01-01"), as.Date("2023-12-31"), by = "day")
  long_rows  <- list()
  for (siteid in SITE_TABLE$siteid) {
    # One daily value per date for a site.
    get_series <- function(df, col) {
      sub <- df[df$siteid == siteid, ]
      sub <- sub[!duplicated(sub$date), ]
      as.numeric(sub[[col]][match(all_dates, sub$date)])
    }
    ndvi <- get_series(ndvi_df, "ndvi")
    lst  <- get_series(lst_df, "lst")
    sm   <- get_series(sm_df, "sm")
    short_idx <- all_dates >= STUDY_START
    long_idx  <- rep(TRUE, length(all_dates))
    idx_short <- index_for_reference(all_dates, sm, lst, ndvi, short_idx)
    idx_long  <- index_for_reference(all_dates, sm, lst, ndvi, long_idx)
    in_study  <- idx_short$weeks >= STUDY_START
    stats     <- compare_series(idx_short$weekly[in_study], idx_long$weekly[in_study], idx_short$weeks[in_study])

    # Position of the 2016-2023 bounds within the 2001-2023 range.
    long_rows[[length(long_rows) + 1]] <- data.frame(
      siteid = siteid, t(round(stats[c("n", "r", "mad", "bias", "max_abs", "mad_2019_2020", "class_same", "class_within_one")], 4)),
      shift_sm   = round(bound_shift(idx_short$bounds$sm, idx_long$bounds$sm), 4),
      shift_lst  = round(bound_shift(idx_short$bounds$lst, idx_long$bounds$lst), 4),
      shift_ndvi = round(bound_shift(idx_short$bounds$ndvi, idx_long$bounds$ndvi), 4),
      frac_extreme_short = round(mean(drought_class(idx_short$weekly[in_study]) == 5, na.rm = TRUE), 4),
      frac_extreme_long  = round(mean(drought_class(idx_long$weekly[in_study]) == 5, na.rm = TRUE), 4)
    )
  }
  write.csv(do.call(rbind, long_rows), file.path(TABLE_DIR, "bounds_long_record.csv"), row.names = FALSE)
} else {
  cat("Long-record point series are missing; skipped the 2001-2023 comparison.\n")
}
cat("Done\n")
