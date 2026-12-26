#!/usr/bin/env Rscript
# Script: step7.4_propagate_uncertainty.R
# Objective: Propagate the errors of the condition indices and the uncertainty of the normalisation period through the 100 m dSMADI at the tower pixels with a Monte Carlo experiment.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-05
# Inputs: <store>/9_revision2/configs/<sitename>_daily.csv (step 7.1).
# Outputs: <store>/9_revision2/tables/{uncertainty_input_errors,uncertainty_summary,uncertainty_by_class,uncertainty_weekly_envelopes}.csv
# Usage: Rscript scripts/analysis/step7.4_propagate_uncertainty.R
# Dependencies: base R; functions/r2_common.R

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

# Shared settings and functions.
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "functions", "r2_common.R"))

# 500 realisations; temporally persistent errors follow an AR(1) process with a coefficient of 0.9.
config_dir <- file.path(R2_DIR, "configs")
N_REAL     <- 500
AR_RHO     <- 0.9
MIN_PAIRS  <- 60
CLASS_BREAKS   <- c(-Inf, log(c(2, 3, 4, 5), base = LOG_BASE), Inf)
ENVELOPE_SITES <- c("CPR", "RIG", "WHR", "YNC")

# Error standard deviation of one condition index, estimated from its disagreement with a second
# estimate. The robust spread of the differences is divided by sqrt(2), which assigns half of the
# difference variance to each estimate.
difference_sd <- function(x, y) {
  d <- x - y
  d <- d[is.finite(d)]
  if (length(d) < MIN_PAIRS) {
    return(NA_real_)
  }
  1.4826 * median(abs(d - median(d))) / sqrt(2)
}

# Matrix of AR(1) errors with unit marginal variance (days in rows, realisations in columns).
ar1_errors <- function(n_days, n_real, rho) {
  e <- matrix(rnorm(n_days * n_real), nrow = n_days, ncol = n_real)
  if (rho > 0) {
    innov_sd <- sqrt(1 - rho^2)
    for (t in 2:n_days) {
      e[t, ] <- rho * e[t - 1, ] + innov_sd * e[t, ]
    }
  }
  e
}

# Hold perturbed indices within the limits of a condition index.
clip_ci <- function(x) {
  x[is.finite(x) & x < CI_LOW]  <- CI_LOW
  x[is.finite(x) & x > CI_HIGH] <- CI_HIGH
  x
}

# Weekly medians of each realisation.
weekly_matrix <- function(daily_mat, week_id) {
  weeks <- sort(unique(week_id))
  out   <- matrix(NA_real_, nrow = length(weeks), ncol = ncol(daily_mat))
  for (k in seq_along(weeks)) {
    sub      <- daily_mat[week_id == weeks[k], , drop = FALSE]
    out[k, ] <- apply(sub, 2, median_na)
  }
  out
}

# Daily tables of all sites.
site_data <- lapply(SITE_TABLE$sitename, function(sitename) {
  d <- read.csv(file.path(config_dir, paste0(sitename, "_daily.csv")))
  d$date <- as.Date(d$date)
  d
})
names(site_data) <- SITE_TABLE$siteid

# Error estimates of each site; a site without enough pairs takes the median of the other sites.
errors <- do.call(rbind, lapply(names(site_data), function(siteid) {
  d <- site_data[[siteid]]
  data.frame(siteid = siteid,
    sd_rsmci = difference_sd(d$rsmci_100m, d$rsmci_tower),
    sd_rtci  = difference_sd(d$rtci_100m, d$rtci_tower),
    sd_vci   = difference_sd(d$vcilag_100m, d$vcilag_mod500m))
}))
errors$filled <- ""
for (col in c("sd_rsmci", "sd_rtci", "sd_vci")) {
  missing <- !is.finite(errors[[col]])
  errors$filled[missing] <- paste(errors$filled[missing], col)
  errors[[col]][missing] <- median(errors[[col]], na.rm = TRUE)
}
errors[c("sd_rsmci", "sd_rtci", "sd_vci")] <- round(errors[c("sd_rsmci", "sd_rtci", "sd_vci")], 4)
write.csv(errors, file.path(TABLE_DIR, "uncertainty_input_errors.csv"), row.names = FALSE)
print(errors)

# A fixed seed makes the experiment repeatable.
summary_rows  <- list()
class_rows    <- list()
envelope_rows <- list()

set.seed(2026)

# Run the scenarios site by site.
for (siteid in names(site_data)) {
  cat("Propagating uncertainty at", siteid, "\n")
  d        <- site_data[[siteid]]
  dates    <- d$date
  n_days   <- length(dates)
  month_id <- as.integer(format(dates, "%m"))
  year_id  <- as.integer(format(dates, "%Y"))
  week_id  <- week_floor(dates)
  weeks    <- sort(unique(week_id))
  err      <- errors[errors$siteid == siteid, ]

  # Unperturbed bounds and condition indices.
  b_sm   <- monthly_bounds(d$sm_grafs_1km, dates)
  b_lst  <- monthly_bounds(d$lst_fused, dates)
  b_ndvi <- monthly_bounds(d$ndvi_fused, dates)
  rsmci_ref <- condition_index(d$sm_grafs_1km, dates, b_sm, reverse = TRUE)
  rtci_ref  <- condition_index(d$lst_fused, dates, b_lst)
  vci_ref   <- condition_index(d$ndvi_fused, dates, b_ndvi)

  # Weekly index of all realisations for one choice of perturbed inputs, error persistence and bound
  # resampling.
  run_scenario <- function(perturb_sm, perturb_lst, perturb_ndvi, rho, resample_bounds) {
    rsmci <- matrix(rsmci_ref, nrow = n_days, ncol = N_REAL)
    rtci  <- matrix(rtci_ref, nrow = n_days, ncol = N_REAL)
    vci   <- matrix(vci_ref, nrow = n_days, ncol = N_REAL)
    if (resample_bounds) {
      # Each realisation draws eight years with replacement to re-estimate the monthly bounds.
      years <- sort(unique(year_id))
      for (r in seq_len(N_REAL)) {
        drawn   <- sample(years, length(years), replace = TRUE)
        ref_pos <- unlist(lapply(drawn, function(y) which(year_id == y)))
        bounds_from <- function(x) {
          b <- matrix(NA_real_, nrow = 12, ncol = 2, dimnames = list(NULL, c("low", "high")))
          for (m in seq_len(12)) {
            vals <- x[ref_pos][month_id[ref_pos] == m]
            if (sum(is.finite(vals)) >= 10) {
              b[m, ] <- quantile(vals, probs = c(CI_LOW, CI_HIGH), na.rm = TRUE)
            }
          }
          b
        }
        rsmci[, r] <- condition_index(d$sm_grafs_1km, dates, bounds_from(d$sm_grafs_1km), reverse = TRUE)
        rtci[, r]  <- condition_index(d$lst_fused, dates, bounds_from(d$lst_fused))
        vci[, r]   <- condition_index(d$ndvi_fused, dates, bounds_from(d$ndvi_fused))
      }
    }
    if (perturb_sm) {
      rsmci <- clip_ci(rsmci + err$sd_rsmci * ar1_errors(n_days, N_REAL, rho))
    }
    if (perturb_lst) {
      rtci <- clip_ci(rtci + err$sd_rtci * ar1_errors(n_days, N_REAL, rho))
    }
    if (perturb_ndvi) {
      vci <- clip_ci(vci + err$sd_vci * ar1_errors(n_days, N_REAL, rho))
    }
    vci_lag <- rbind(vci[(VCI_LAG + 1):n_days, , drop = FALSE], matrix(NA_real_, nrow = VCI_LAG, ncol = N_REAL))
    daily   <- log(rsmci * rtci / vci_lag + 1, base = LOG_BASE)
    daily[!is.finite(daily)] <- NA
    weekly_matrix(daily, week_id)
  }

  # Unperturbed weekly index and its drought classes.
  ref_daily  <- smadi_index(rsmci_ref, rtci_ref, vci_ref)
  ref_weekly <- as.numeric(tapply(ref_daily, week_id, median_na))
  ref_class  <- as.integer(cut(ref_weekly, breaks = CLASS_BREAKS, labels = FALSE))
  signal_sd  <- sd(ref_weekly, na.rm = TRUE)

  # Each scenario sets: perturb soil moisture, LST and NDVI, the AR(1) coefficient, and resample the
  # bounds.
  scenarios <- list(
    all_inputs_independent           = list(TRUE, TRUE, TRUE, 0, FALSE),
    all_inputs_persistent            = list(TRUE, TRUE, TRUE, AR_RHO, FALSE),
    soil_moisture_only_persistent    = list(TRUE, FALSE, FALSE, AR_RHO, FALSE),
    lst_only_persistent              = list(FALSE, TRUE, FALSE, AR_RHO, FALSE),
    ndvi_only_persistent             = list(FALSE, FALSE, TRUE, AR_RHO, FALSE),
    bounds_only                      = list(FALSE, FALSE, FALSE, 0, TRUE),
    all_inputs_persistent_and_bounds = list(TRUE, TRUE, TRUE, AR_RHO, TRUE)
  )

  # Summarise the spread and the class agreement of each scenario.
  for (scenario_name in names(scenarios)) {
    sc       <- scenarios[[scenario_name]]
    week_mc  <- run_scenario(sc[[1]], sc[[2]], sc[[3]], sc[[4]], sc[[5]])
    week_sd  <- apply(week_mc, 1, sd, na.rm = TRUE)
    q05      <- apply(week_mc, 1, quantile, probs = 0.05, na.rm = TRUE)
    q95      <- apply(week_mc, 1, quantile, probs = 0.95, na.rm = TRUE)
    mc_class <- matrix(as.integer(cut(week_mc, breaks = CLASS_BREAKS, labels = FALSE)), nrow = nrow(week_mc))
    same     <- rowMeans(mc_class == ref_class, na.rm = TRUE)
    within1  <- rowMeans(abs(mc_class - ref_class) <= 1, na.rm = TRUE)
    # Agreement of each realisation with the unperturbed weekly series.
    r_real   <- apply(week_mc, 2, function(x) spearman(x, ref_weekly))
    valid    <- is.finite(ref_weekly) & is.finite(week_sd)
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      siteid = siteid, scenario = scenario_name, n_weeks = sum(valid),
      sd_median = round(median(week_sd[valid]), 4),
      sd_p90 = round(quantile(week_sd[valid], 0.9), 4),
      width90_median = round(median((q95 - q05)[valid]), 4),
      signal_sd = round(signal_sd, 4),
      noise_to_signal = round(median(week_sd[valid]) / signal_sd, 3),
      class_same = round(mean(same[valid]), 3),
      class_within_one = round(mean(within1[valid]), 3),
      rank_agreement_median = round(median(r_real, na.rm = TRUE), 3),
      row.names = NULL
    )
    if (scenario_name == "all_inputs_persistent_and_bounds") {
      for (cls in seq_len(5)) {
        sel <- which(valid & ref_class == cls)
        if (length(sel) >= 5) {
          class_rows[[length(class_rows) + 1]] <- data.frame(
            siteid = siteid, drought_class = cls, n_weeks = length(sel),
            sd_median = round(median(week_sd[sel]), 4),
            class_same = round(mean(same[sel]), 3),
            class_within_one = round(mean(within1[sel]), 3)
          )
        }
      }
      if (siteid %in% ENVELOPE_SITES) {
        envelope_rows[[length(envelope_rows) + 1]] <- data.frame(
          siteid = siteid, week = weeks, reference = round(ref_weekly, 4),
          q05 = round(q05, 4), q95 = round(q95, 4), sd = round(week_sd, 4)
        )
      }
    }
  }
}

# Write the tables.
write.csv(do.call(rbind, summary_rows), file.path(TABLE_DIR, "uncertainty_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, class_rows), file.path(TABLE_DIR, "uncertainty_by_class.csv"), row.names = FALSE)
write.csv(do.call(rbind, envelope_rows), file.path(TABLE_DIR, "uncertainty_weekly_envelopes.csv"), row.names = FALSE)
cat("Done\n")
