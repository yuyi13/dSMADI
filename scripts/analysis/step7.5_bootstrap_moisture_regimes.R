#!/usr/bin/env Rscript
# Script: step7.5_bootstrap_moisture_regimes.R
# Objective: Store the moving-block bootstrap replicates of the correlation between weekly dSMADI or SMADI and tower ESI within terciles of in-situ surface soil moisture, so that their distributions can be drawn.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-05
# Last updated: 2026-12-05
# Inputs: <store>/9_revision2/configs/<sitename>_weekly.csv (step 7.1); <store>/9_revision2/tables/regime_stratification.csv (step 7.2), for the consistency check.
# Outputs: <store>/9_revision2/tables/regime_bootstrap.csv
# Usage: Rscript scripts/analysis/step7.5_bootstrap_moisture_regimes.R
# Dependencies: base R; functions/r2_common.R

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

# Shared settings and functions.
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "functions", "r2_common.R"))

# Settings shared with step 7.2.
config_dir <- file.path(R2_DIR, "configs")
N_BOOT     <- 2000
BLOCK_LEN  <- 8
INDEX_COLS <- c("cfg_A_5km_smap", "cfg_F_100m_grafs")
STRATA     <- c("dry", "intermediate", "wet")

boot_rows <- vector("list", nrow(SITE_TABLE))

# Sites with at least 60 complete weeks are split into dry, intermediate and wet terciles.
for (i in seq_len(nrow(SITE_TABLE))) {
  sitename <- SITE_TABLE$sitename[i]
  siteid   <- SITE_TABLE$siteid[i]
  w        <- read.csv(file.path(config_dir, paste0(sitename, "_weekly.csv")))
  ok       <- complete.cases(w[, c(INDEX_COLS, "esi_tower", "sm_surface")])
  if (sum(ok) < 60) {
    next
  }
  sub    <- w[ok, ]
  breaks <- quantile(sub$sm_surface, probs = c(1 / 3, 2 / 3))
  strata <- ifelse(sub$sm_surface <= breaks[1], "dry", ifelse(sub$sm_surface > breaks[2], "wet", "intermediate"))

  # The seed and the order of the draws follow step 7.2, so the replicates are those behind the
  # confidence intervals of regime_stratification.csv.
  set.seed(42)
  site_rows <- list()
  for (stratum in STRATA) {
    s_df     <- sub[strata == stratum, ]
    idx_list <- block_bootstrap_indices(nrow(s_df), min(BLOCK_LEN, 4), N_BOOT)
    for (index_col in INDEX_COLS) {
      boot <- vapply(idx_list, function(idx) spearman(s_df[[index_col]][idx], s_df$esi_tower[idx]), numeric(1))
      site_rows[[length(site_rows) + 1]] <- data.frame(
        siteid = siteid, stratum = stratum, index = index_col, n_weeks = nrow(s_df),
        replicate = seq_len(N_BOOT), rho = round(boot, 4)
      )
    }
  }
  boot_rows[[i]] <- do.call(rbind, site_rows)
}

# Write the replicates.
boot_df <- do.call(rbind, boot_rows)
write.csv(boot_df, file.path(TABLE_DIR, "regime_bootstrap.csv"), row.names = FALSE)

# Consistency check against the intervals of step 7.2.
ref <- read.csv(file.path(TABLE_DIR, "regime_stratification.csv"))
ref <- ref[ref$stratum %in% STRATA, ]
key <- paste(boot_df$siteid, boot_df$stratum, boot_df$index)
low  <- tapply(boot_df$rho, key, quantile, probs = 0.025, na.rm = TRUE)
high <- tapply(boot_df$rho, key, quantile, probs = 0.975, na.rm = TRUE)
ref_key  <- paste(ref$siteid, ref$stratum, ref$index)
max_diff <- max(abs(low[ref_key] - ref$ci_low), abs(high[ref_key] - ref$ci_high))
cat(sprintf("Sites: %d; replicates: %d; largest difference from the stored intervals: %.4f\n",
  length(unique(boot_df$siteid)), nrow(boot_df), max_diff))
