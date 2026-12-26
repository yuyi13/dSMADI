#!/usr/bin/env Rscript
# Script: step5.4_relate_decomposition_to_aridity.R
# Objective: Relate the relative importance of the lagged vegetation term at the 12 OzFlux tower pixels to site water availability, to separate the effect of vegetation type from that of aridity.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-05
# Last updated: 2026-12-05
# Inputs: <store>/9_revision2/tables/decomposition_common_sm.csv (step 5.3) and site_summary.csv (step 7.2).
# Outputs: <store>/9_revision2/tables/decomposition_aridity.csv
# Usage: Rscript scripts/analysis/step5.4_relate_decomposition_to_aridity.R
# Dependencies: base R (stats); functions/r2_common.R

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

# Shared settings and functions.
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "functions", "r2_common.R"))

# Relative importance by configuration, and the site descriptors.
decomposition <- read.csv(file.path(TABLE_DIR, "decomposition_common_sm.csv"), stringsAsFactors = FALSE)
site_summary  <- read.csv(file.path(TABLE_DIR, "site_summary.csv"), stringsAsFactors = FALSE)

# The ratio of mean annual precipitation to tower PET and the median tower ESI describe site water
# availability.
predictors <- c(aridity_p_pet = "Precipitation / PET", esi_median = "Median tower ESI")
configs    <- unique(decomposition$config)
rows       <- vector("list", length(configs) * length(predictors))
k          <- 0

# Spearman correlation across sites for each configuration and descriptor.
for (config in configs) {
  sub <- decomposition[decomposition$config == config, ]
  sub <- merge(sub, site_summary[, c("siteid", names(predictors))], by = "siteid")
  for (predictor in names(predictors)) {
    ok   <- is.finite(sub$vcilag) & is.finite(sub[[predictor]])

    # Exact p values are unavailable with ties, so the warning of the asymptotic fallback is
    # suppressed.
    test <- suppressWarnings(cor.test(sub$vcilag[ok], sub[[predictor]][ok], method = "spearman"))
    k    <- k + 1
    rows[[k]] <- data.frame(
      config    = config,
      predictor = predictors[[predictor]],
      n_sites   = sum(ok),
      spearman  = round(unname(test$estimate), 3),
      p_value   = signif(test$p.value, 3)
    )
  }
}

# Write and show the result.
out <- do.call(rbind, rows)
write.csv(out, file.path(TABLE_DIR, "decomposition_aridity.csv"), row.names = FALSE)
print(out, row.names = FALSE)
