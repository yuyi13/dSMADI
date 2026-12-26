#!/usr/bin/env Rscript
# Script: r2_common.R
# Objective: Provide the constants and functions shared by the site-level analyses of SMADI and dSMADI.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-05
# Inputs: <store>/9_revision2/tower_series/<sitename>_daily_pixel_series.csv and <sitename>_tower_daily.csv; site table <store>/code/analytic_scripts/0_study_sites.csv.
# Outputs: Functions and constants for the scripts that source this file.
# Usage: source(file.path(script_dir, "functions", "r2_common.R")); the environment variable R2_BASE_DIR points to another copy of the project folder
# Dependencies: base R (stats)

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

# The project folder of the original run is the default; a copy with the same layout can be given
# through R2_BASE_DIR.
BASE_DIR   <- Sys.getenv("R2_BASE_DIR", unset = "/scratch/dt1/yy4778/agri_drought")
R2_DIR     <- file.path(BASE_DIR, "9_revision2")
SERIES_DIR <- file.path(R2_DIR, "tower_series")
TABLE_DIR  <- file.path(R2_DIR, "tables")
FIGURE_DIR <- file.path(R2_DIR, "figures")

# Study period, vegetation lag (days), base of the logarithm and the percentiles that bound the
# condition indices.
STUDY_START <- as.Date("2016-01-01")
STUDY_END   <- as.Date("2023-12-31")
VCI_LAG     <- 14
LOG_BASE    <- 40
CI_LOW      <- 0.025
CI_HIGH     <- 0.975

# Sites of the study.
SITE_TABLE <- read.csv(file.path(BASE_DIR, "code", "analytic_scripts", "0_study_sites.csv"))

# IGBP classes and mean annual precipitation follow Table 3 of the paper.
SITE_INFO <- data.frame(
  siteid    = c("ALP", "CPR", "CUM", "GAP", "GIN", "RIG", "SAM", "TUM", "WAR", "WHR", "WOM", "YNC"),
  igbp      = c("GRA", "SAV", "EBF", "GRA", "WSA", "CRO", "GRA", "EBF", "EBF", "EBF", "EBF", "CRO"),
  precip_mm = c(1274, 240, 800, 736, 641, 446, 1102, 1000, 1700, 558, 650, 465)
)

# Start of the week (Sunday), as used for Figs. 12 and 13 of the paper.
week_floor <- function(date_vec) {
  date_vec - as.integer(format(date_vec, "%w"))
}

# Median that returns NA when every value is missing.
median_na <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  median(x, na.rm = TRUE)
}

# Daily pixel and tower tables of one site, merged by date.
load_site <- function(sitename) {
  pixel_df <- read.csv(file.path(SERIES_DIR, paste0(sitename, "_daily_pixel_series.csv")))
  tower_df <- read.csv(file.path(SERIES_DIR, paste0(sitename, "_tower_daily.csv")))
  pixel_df$date <- as.Date(pixel_df$date)
  tower_df$date <- as.Date(tower_df$date)
  merged <- merge(pixel_df, tower_df, by = "date", all.x = TRUE)
  merged[order(merged$date), ]
}

# Bounds of each calendar month (2.5th and 97.5th percentiles) over a reference set of dates.
monthly_bounds <- function(x, dates, ref_idx = NULL) {
  if (is.null(ref_idx)) {
    ref_idx <- dates >= STUDY_START & dates <= STUDY_END
  }
  month_id <- as.integer(format(dates, "%m"))
  bounds   <- matrix(NA_real_, nrow = 12, ncol = 2, dimnames = list(NULL, c("low", "high")))
  for (m in seq_len(12)) {
    vals <- x[ref_idx & month_id == m]
    if (sum(is.finite(vals)) >= 10) {
      bounds[m, ] <- quantile(vals, probs = c(CI_LOW, CI_HIGH), na.rm = TRUE)
    }
  }
  bounds
}

# Condition index from a raw series and monthly bounds; reverse = TRUE gives (max - x) / (max -
# min).
condition_index <- function(x, dates, bounds, reverse = FALSE) {
  month_id <- as.integer(format(dates, "%m"))
  low      <- bounds[month_id, "low"]
  high     <- bounds[month_id, "high"]
  ci       <- if (reverse) {
    (high - x) / (high - low)
  } else {
    (x - low) / (high - low)
  }
  ci[is.finite(ci) & ci < CI_LOW]  <- CI_LOW
  ci[is.finite(ci) & ci > CI_HIGH] <- CI_HIGH
  ci[!is.finite(ci)] <- NA
  ci
}

# Shift a daily series so that position t holds the value observed lag_days later.
lead_series <- function(x, lag_days) {
  n <- length(x)
  if (lag_days == 0) {
    return(x)
  }
  if (lag_days > 0) {
    return(c(x[(lag_days + 1):n], rep(NA_real_, lag_days)))
  }
  c(rep(NA_real_, -lag_days), x[seq_len(n + lag_days)])
}

# Logarithmically transformed SMADI from daily condition indices.
smadi_index <- function(rsmci, rtci, vci, lag_days = VCI_LAG) {
  raw <- rsmci * rtci / lead_series(vci, lag_days)
  out <- log(raw + 1, base = LOG_BASE)
  out[!is.finite(out)] <- NA
  out
}

# Weekly medians of the columns of a data frame.
weekly_table <- function(df, cols) {
  week_id <- week_floor(df$date)
  weeks   <- sort(unique(week_id))
  out     <- data.frame(week = weeks)
  for (col in cols) {
    out[[col]] <- as.numeric(tapply(df[[col]], week_id, median_na)[as.character(weeks)])
  }
  out
}

# Spearman correlation; NA with fewer than 10 pairs.
spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10) {
    return(NA_real_)
  }
  suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
}

# Moving-block bootstrap indices for a time-ordered sample of length n.
block_bootstrap_indices <- function(n, block_len, n_boot) {
  n_blocks <- ceiling(n / block_len)
  lapply(seq_len(n_boot), function(b) {
    starts <- sample.int(max(1, n - block_len + 1), n_blocks, replace = TRUE)
    idx    <- as.vector(vapply(starts, function(s) s + seq_len(block_len) - 1, numeric(block_len)))
    idx[idx <= n][seq_len(min(n, sum(idx <= n)))]
  })
}

# Spearman correlations of several candidate columns with one reference on a shared sample, with
# moving-block bootstrap confidence intervals.
shared_sample_correlations <- function(week_df, candidates, reference, block_len = 8, n_boot = 2000, seed = 42) {
  ok  <- complete.cases(week_df[, c(candidates, reference), drop = FALSE])
  sub <- week_df[ok, , drop = FALSE]
  n   <- nrow(sub)
  if (n < 20) {
    return(NULL)
  }
  point <- vapply(candidates, function(v) spearman(sub[[v]], sub[[reference]]), numeric(1))
  set.seed(seed)
  idx_list <- block_bootstrap_indices(n, block_len, n_boot)
  boot_mat <- vapply(idx_list, function(idx) {
    vapply(candidates, function(v) spearman(sub[[v]][idx], sub[[reference]][idx]), numeric(1))
  }, numeric(length(candidates)))
  if (length(candidates) == 1) {
    boot_mat <- matrix(boot_mat, nrow = 1)
  }
  rownames(boot_mat) <- candidates
  list(
    n     = n,
    point = point,
    low   = apply(boot_mat, 1, quantile, probs = 0.025, na.rm = TRUE),
    high  = apply(boot_mat, 1, quantile, probs = 0.975, na.rm = TRUE),
    boot  = boot_mat
  )
}

# Taylor series relative importance of rSMCI, rTCI and lagged VCI, following Eqs. 10 to 13 of the
# paper.
taylor_importance <- function(a, b, c) {
  ok <- is.finite(a) & is.finite(b) & is.finite(c) & c > 0
  a  <- a[ok]
  b  <- b[ok]
  c  <- c[ok]
  if (length(a) < 30) {
    return(c(rsmci = NA_real_, rtci = NA_real_, vcilag = NA_real_, n = length(a)))
  }
  a_bar <- mean(a)
  b_bar <- mean(b)
  c_bar <- mean(c)
  den   <- log(LOG_BASE) * (1 + a_bar * b_bar / c_bar)
  grad  <- c(b_bar / (c_bar * den), a_bar / (c_bar * den), -a_bar * b_bar / (c_bar^2 * den))
  cov_m <- stats::cov(cbind(a, b, c))
  main  <- grad^2 * diag(cov_m)
  inter <- c(
    grad[1] * grad[2] * cov_m[1, 2] + grad[1] * grad[3] * cov_m[1, 3],
    grad[1] * grad[2] * cov_m[1, 2] + grad[2] * grad[3] * cov_m[2, 3],
    grad[1] * grad[3] * cov_m[1, 3] + grad[2] * grad[3] * cov_m[2, 3]
  )
  contrib <- main + inter
  contrib[!is.finite(contrib)] <- 0
  total   <- sum(contrib)
  rel     <- unname(if (total > 0) {
    contrib / total
  } else {
    rep(NA_real_, 3)
  })
  c(rsmci = rel[1], rtci = rel[2], vcilag = rel[3], n = length(a))
}
