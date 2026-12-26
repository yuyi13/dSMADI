#!/usr/bin/env Rscript
# Script: step7.2_run_site_level_tests.R
# Objective: Test the controlled SMADI configurations, the index components, the moisture-regime strata and the lead-lag behaviour against tower references at the 12 OzFlux sites.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-04
# Inputs: <store>/9_revision2/configs/<sitename>_daily.csv and <sitename>_weekly.csv (step 7.1).
# Outputs: <store>/9_revision2/tables/{controlled_configurations,controlled_differences,controlled_landsat_days,landsat_only_summary,component_correlations,regime_stratification,regime_pooled,lead_lag,site_summary}.csv
# Usage: Rscript scripts/analysis/step7.2_run_site_level_tests.R
# Dependencies: base R; functions/r2_common.R

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

# Shared settings and functions.
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "functions", "r2_common.R"))

# Block bootstrap of 2,000 replicates with 8-week blocks; lags of up to 8 weeks.
config_dir <- file.path(R2_DIR, "configs")
N_BOOT     <- 2000
BLOCK_LEN  <- 8
MAX_LAG    <- 8

# Configurations of step 7.1 that are compared.
CONFIGS <- c("cfg_A_5km_smap", "cfg_B_5km_grafs", "cfg_C_native_grafs", "cfg_C2_native_smap",
  "cfg_D_fused5km_grafs", "cfg_E_fused1km_grafs", "cfg_F_100m_grafs", "cfg_G_100m_smap")

# Paired contrasts. Agreement with ESI is expressed as -rho, so a positive difference means that the
# first configuration agrees more strongly with tower ESI.
CONTRASTS <- list(
  published_100m_vs_5km    = c("cfg_F_100m_grafs", "cfg_A_5km_smap"),
  support_only_100m_vs_5km = c("cfg_F_100m_grafs", "cfg_D_fused5km_grafs"),
  support_only_100m_vs_1km = c("cfg_F_100m_grafs", "cfg_E_fused1km_grafs"),
  sm_product_at_5km        = c("cfg_B_5km_grafs", "cfg_A_5km_smap"),
  sm_product_at_100m       = c("cfg_F_100m_grafs", "cfg_G_100m_smap"),
  fusion_vs_native         = c("cfg_F_100m_grafs", "cfg_C_native_grafs"),
  same_sm_smap_100m_vs_5km = c("cfg_G_100m_smap", "cfg_A_5km_smap")
)

# Weekly and daily tables of one site.
read_weekly <- function(sitename) {
  w <- read.csv(file.path(config_dir, paste0(sitename, "_weekly.csv")))
  w$week <- as.Date(w$week)
  w
}

read_daily <- function(sitename) {
  d <- read.csv(file.path(config_dir, paste0(sitename, "_daily.csv")))
  d$date <- as.Date(d$date)
  d
}

# Each list collects the rows of one output table.
config_rows   <- list()
diff_rows     <- list()
landsat_rows  <- list()
landsat_summary_rows <- list()
comp_rows     <- list()
regime_rows   <- list()
lag_rows      <- list()
summary_rows  <- list()

# Run the tests site by site.
for (i in seq_len(nrow(SITE_TABLE))) {
  sitename <- SITE_TABLE$sitename[i]
  siteid   <- SITE_TABLE$siteid[i]
  cat("Testing", sitename, "\n")
  w <- read_weekly(sitename)
  d <- read_daily(sitename)

  # ---- 1. Controlled configurations against tower ESI and soil moisture ----
  for (reference in c("esi_tower", "sm_root", "sm_surface")) {
    res <- shared_sample_correlations(w, CONFIGS, reference, BLOCK_LEN, N_BOOT)
    if (is.null(res)) {
      next
    }
    config_rows[[length(config_rows) + 1]] <- data.frame(
      siteid = siteid, reference = reference, config = CONFIGS, n_weeks = res$n,
      rho = round(res$point, 3), ci_low = round(res$low, 3), ci_high = round(res$high, 3),
      row.names = NULL
    )
    for (contrast_name in names(CONTRASTS)) {
      pair   <- CONTRASTS[[contrast_name]]
      d_boot <- -(res$boot[pair[1], ] - res$boot[pair[2], ])
      diff_rows[[length(diff_rows) + 1]] <- data.frame(
        siteid = siteid, reference = reference, contrast = contrast_name, n_weeks = res$n,
        delta_agreement = round(-(res$point[[pair[1]]] - res$point[[pair[2]]]), 3),
        ci_low = round(quantile(d_boot, 0.025, na.rm = TRUE), 3),
        ci_high = round(quantile(d_boot, 0.975, na.rm = TRUE), 3),
        row.names = NULL
      )
    }
  }

  # ---- 2. Landsat-only clear-day baseline (days with a clear Landsat acquisition) ----
  landsat_set <- c("cfg_A_5km_smap", "cfg_D_fused5km_grafs", "cfg_F_100m_grafs", "cfg_H_landsat_grafs")
  ok <- complete.cases(d[, c(landsat_set, "esi_tower")])
  if (sum(ok) >= 15) {
    landsat_rows[[length(landsat_rows) + 1]] <- data.frame(
      siteid = siteid, config = landsat_set, n_days = sum(ok),
      rho = round(vapply(landsat_set, function(v) spearman(d[[v]][ok], d$esi_tower[ok]), numeric(1)), 3),
      row.names = NULL
    )
  }
  n_fused_days   <- sum(is.finite(d$cfg_F_100m_grafs))
  n_landsat_days <- sum(is.finite(d$cfg_H_landsat_grafs))

  # Availability of the Landsat-only index and its agreement with the fused index on common days.
  week_id   <- week_floor(d$date)
  pair_ok   <- is.finite(d$cfg_F_100m_grafs) & is.finite(d$cfg_H_landsat_grafs)
  triple_ok <- pair_ok & is.finite(d$esi_tower)
  landsat_summary_rows[[length(landsat_summary_rows) + 1]] <- data.frame(
    siteid = siteid,
    n_landsat_lst_days = sum(is.finite(d$lst_landsat)),
    n_landsat_index_days = n_landsat_days,
    n_fused_index_days = n_fused_days,
    pct_weeks_landsat = round(100 * mean(tapply(is.finite(d$cfg_H_landsat_grafs), week_id, any)), 1),
    pct_weeks_fused = round(100 * mean(tapply(is.finite(d$cfg_F_100m_grafs), week_id, any)), 1),
    n_common_days = sum(pair_ok),
    rho_fused_vs_landsat = if (sum(pair_ok) >= 10) {
      round(spearman(d$cfg_F_100m_grafs[pair_ok], d$cfg_H_landsat_grafs[pair_ok]), 3)
    } else {
      NA
    },
    n_common_esi_days = sum(triple_ok),
    rho_esi_landsat = if (sum(triple_ok) >= 15) {
      round(spearman(d$cfg_H_landsat_grafs[triple_ok], d$esi_tower[triple_ok]), 3)
    } else {
      NA
    },
    rho_esi_fused = if (sum(triple_ok) >= 15) {
      round(spearman(d$cfg_F_100m_grafs[triple_ok], d$esi_tower[triple_ok]), 3)
    } else {
      NA
    },
    row.names = NULL
  )

  # ---- 3. Evaluation of each component ----
  for (scale_name in c("5km", "100m")) {
    w$full_tmp <- if (scale_name == "5km") {
      w$cfg_A_5km_smap
    } else {
      w$cfg_F_100m_grafs
    }
    vars <- c(rsmci = paste0("rsmci_", scale_name), rtci = paste0("rtci_", scale_name),
      vcilag = paste0("vcilag_", scale_name), partial = paste0("partial_", scale_name), full = "full_tmp")
    res <- shared_sample_correlations(w, unname(vars), "esi_tower", BLOCK_LEN, N_BOOT)

    # Daily samples on ECOSTRESS acquisition days at the tower pixel.
    d$full_tmp <- if (scale_name == "5km") {
      d$cfg_A_5km_smap
    } else {
      d$cfg_F_100m_grafs
    }
    eco_ok <- complete.cases(d[, c(unname(vars), "esi_eco")])
    tower_ref <- c(rsmci = "rsmci_tower", rtci = "rtci_tower", vcilag = NA, partial = "partial_tower", full = "smadi_tower")
    for (v in names(vars)) {
      col <- vars[[v]]
      rho_tower_ref <- if (is.na(tower_ref[[v]])) {
        NA_real_
      } else {
        spearman(w[[col]], w[[tower_ref[[v]]]])
      }
      n_tower_ref   <- if (is.na(tower_ref[[v]])) {
        NA_integer_
      } else {
        sum(is.finite(w[[col]]) & is.finite(w[[tower_ref[[v]]]]))
      }
      comp_rows[[length(comp_rows) + 1]] <- data.frame(
        siteid = siteid, scale = scale_name, variable = v,
        n_weeks_esi = if (is.null(res)) {
          NA
        } else {
          res$n
        },
        rho_esi_tower = if (is.null(res)) {
          NA
        } else {
          round(res$point[[col]], 3)
        },
        ci_low = if (is.null(res)) {
          NA
        } else {
          round(res$low[[col]], 3)
        },
        ci_high = if (is.null(res)) {
          NA
        } else {
          round(res$high[[col]], 3)
        },
        n_days_eco = sum(eco_ok),
        rho_esi_ecostress = if (sum(eco_ok) >= 15) {
          round(spearman(d[[col]][eco_ok], d$esi_eco[eco_ok]), 3)
        } else {
          NA
        },
        n_weeks_tower_counterpart = n_tower_ref,
        rho_tower_counterpart = round(rho_tower_ref, 3),
        row.names = NULL
      )
    }
  }

  # ---- 4. Moisture-regime strata (terciles of in-situ surface soil moisture) ----
  ok <- complete.cases(w[, c("cfg_A_5km_smap", "cfg_F_100m_grafs", "esi_tower", "sm_surface")])
  if (sum(ok) >= 60) {
    sub    <- w[ok, ]
    breaks <- quantile(sub$sm_surface, probs = c(1 / 3, 2 / 3))
    strata <- ifelse(sub$sm_surface <= breaks[1], "dry", ifelse(sub$sm_surface > breaks[2], "wet", "intermediate"))
    set.seed(42)
    boot_store <- list()
    for (stratum in c("dry", "intermediate", "wet")) {
      s_df <- sub[strata == stratum, ]
      idx_list <- block_bootstrap_indices(nrow(s_df), min(BLOCK_LEN, 4), N_BOOT)
      for (index_col in c("cfg_A_5km_smap", "cfg_F_100m_grafs")) {
        boot <- vapply(idx_list, function(idx) spearman(s_df[[index_col]][idx], s_df$esi_tower[idx]), numeric(1))
        boot_store[[paste(stratum, index_col)]] <- boot
        regime_rows[[length(regime_rows) + 1]] <- data.frame(
          siteid = siteid, stratum = stratum, index = index_col, n_weeks = nrow(s_df),
          rho = round(spearman(s_df[[index_col]], s_df$esi_tower), 3),
          ci_low = round(quantile(boot, 0.025, na.rm = TRUE), 3),
          ci_high = round(quantile(boot, 0.975, na.rm = TRUE), 3),
          esi_sd = round(sd(s_df$esi_tower), 3),
          index_sd = round(sd(s_df[[index_col]]), 3),
          row.names = NULL
        )
      }
    }
    for (index_col in c("cfg_A_5km_smap", "cfg_F_100m_grafs")) {
      d_boot <- boot_store[[paste("dry", index_col)]] - boot_store[[paste("wet", index_col)]]
      regime_rows[[length(regime_rows) + 1]] <- data.frame(
        siteid = siteid, stratum = "dry_minus_wet", index = index_col, n_weeks = nrow(sub),
        rho = round(spearman(sub[[index_col]][strata == "dry"], sub$esi_tower[strata == "dry"]) -
          spearman(sub[[index_col]][strata == "wet"], sub$esi_tower[strata == "wet"]), 3),
        ci_low = round(quantile(d_boot, 0.025, na.rm = TRUE), 3),
        ci_high = round(quantile(d_boot, 0.975, na.rm = TRUE), 3),
        esi_sd = NA, index_sd = NA, row.names = NULL
      )
    }
  }

  # ---- 5. Lead-lag analysis on a continuous weekly sequence, for raw series and for anomalies from
  # the mean seasonal cycle ----
  all_weeks <- data.frame(week = seq(min(w$week), max(w$week), by = 7))
  wc <- merge(all_weeks, w, by = "week", all.x = TRUE)
  wc <- wc[order(wc$week), ]
  week_of_year <- as.integer(format(wc$week, "%U"))
  deseason <- function(x) {
    clim <- tapply(x, week_of_year, function(v) if (sum(is.finite(v)) >= 3) {
      mean(v, na.rm = TRUE)
    } else {
      NA_real_
    })
    x - as.numeric(clim[as.character(week_of_year)])
  }
  shift_weeks <- function(x, k) {
    n <- length(x)
    if (k == 0) {
      return(x)
    }
    if (k > 0) {
      return(c(x[(k + 1):n], rep(NA_real_, k)))
    }
    c(rep(NA_real_, -k), x[seq_len(n + k)])
  }

  # Each pair is (leading candidate X, target Y); lag k > 0 correlates X(t) with Y(t + k).
  pairs <- list(
    dsmadi_lag14_vs_esi = c("cfg_F_100m_grafs", "esi_tower"),
    dsmadi_lag0_vs_esi  = c("dsmadi_lag0", "esi_tower"),
    dsmadi_lagm14_vs_esi = c("dsmadi_lagminus", "esi_tower"),
    partial100m_vs_esi  = c("partial_100m", "esi_tower"),
    esi_vs_sm_surface   = c("esi_tower", "sm_surface"),
    esi_vs_sm_root      = c("esi_tower", "sm_root"),
    esi_vs_rsmci_100m   = c("esi_tower", "rsmci_100m"),
    esi_vs_vcilag0_100m = c("esi_tower", "vcilag_100m")
  )
  for (pair_name in names(pairs)) {
    x_raw <- wc[[pairs[[pair_name]][1]]]
    y_raw <- wc[[pairs[[pair_name]][2]]]
    if (sum(is.finite(x_raw) & is.finite(y_raw)) < 40) {
      next
    }
    for (series_type in c("raw", "anomaly")) {
      x <- if (series_type == "raw") {
        x_raw
      } else {
        deseason(x_raw)
      }
      y <- if (series_type == "raw") {
        y_raw
      } else {
        deseason(y_raw)
      }
      for (k in seq(-MAX_LAG, MAX_LAG)) {
        y_shift <- shift_weeks(y, k)
        lag_rows[[length(lag_rows) + 1]] <- data.frame(
          siteid = siteid, pair = pair_name, series = series_type, lag_weeks = k,
          n = sum(is.finite(x) & is.finite(y_shift)), rho = round(spearman(x, y_shift), 3),
          row.names = NULL
        )
      }
    }
  }

  # ---- 6. Site summary ----
  year_frac <- sum(is.finite(d$pet_mm)) / 365.25
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    siteid = siteid,
    n_esi_weeks = sum(is.finite(w$esi_tower)),
    n_esi_days = sum(is.finite(d$esi_tower)),
    esi_median = round(median(d$esi_tower_raw, na.rm = TRUE), 3),
    pet_mm_day = round(mean(d$pet_mm, na.rm = TRUE), 2),
    aet_mm_day = round(mean(d$aet_mm, na.rm = TRUE), 2),
    n_fused_days = n_fused_days,
    n_landsat_days = n_landsat_days,
    n_eco_days = sum(is.finite(d$esi_eco)),
    n_root_weeks = sum(is.finite(w$sm_root)),
    row.names = NULL
  )
}

# Write the tables.
write_out <- function(rows, name) {
  if (length(rows) > 0) {
    write.csv(do.call(rbind, rows), file.path(TABLE_DIR, name), row.names = FALSE)
  }
}
write_out(config_rows, "controlled_configurations.csv")
write_out(diff_rows, "controlled_differences.csv")
write_out(landsat_rows, "controlled_landsat_days.csv")
write_out(landsat_summary_rows, "landsat_only_summary.csv")
write_out(comp_rows, "component_correlations.csv")
write_out(regime_rows, "regime_stratification.csv")
write_out(lag_rows, "lead_lag.csv")

summary_df <- merge(do.call(rbind, summary_rows), SITE_INFO, by = "siteid")
summary_df$aridity_p_pet <- round(summary_df$precip_mm / (summary_df$pet_mm_day * 365.25), 3)
write.csv(summary_df, file.path(TABLE_DIR, "site_summary.csv"), row.names = FALSE)

# Pooled regime summary: Fisher z average across sites, weighted by n - 3, and a paired Wilcoxon
# test of dry against wet.
regime_df <- do.call(rbind, regime_rows)
pooled_rows <- list()
for (index_col in unique(regime_df$index)) {
  for (stratum in c("dry", "intermediate", "wet")) {
    sub <- regime_df[regime_df$index == index_col & regime_df$stratum == stratum & is.finite(regime_df$rho), ]
    wts <- pmax(sub$n_weeks - 3, 1)
    z   <- atanh(pmax(pmin(sub$rho, 0.999), -0.999))
    pooled_rows[[length(pooled_rows) + 1]] <- data.frame(
      index = index_col, stratum = stratum, n_sites = nrow(sub),
      pooled_rho = round(tanh(sum(wts * z) / sum(wts)), 3),
      median_rho = round(median(sub$rho), 3)
    )
  }
  dry <- regime_df[regime_df$index == index_col & regime_df$stratum == "dry", c("siteid", "rho")]
  wet <- regime_df[regime_df$index == index_col & regime_df$stratum == "wet", c("siteid", "rho")]
  both <- merge(dry, wet, by = "siteid", suffixes = c("_dry", "_wet"))
  wt   <- suppressWarnings(wilcox.test(both$rho_dry, both$rho_wet, paired = TRUE))
  pooled_rows[[length(pooled_rows) + 1]] <- data.frame(
    index = index_col, stratum = "wilcoxon_dry_vs_wet_p", n_sites = nrow(both),
    pooled_rho = round(wt$p.value, 4), median_rho = round(median(both$rho_dry - both$rho_wet), 3)
  )
}
write.csv(do.call(rbind, pooled_rows), file.path(TABLE_DIR, "regime_pooled.csv"), row.names = FALSE)
cat("Done\n")
