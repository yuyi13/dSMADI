#!/usr/bin/env Rscript
# Script: step3.2_correlate_smadi_spei_signed.R
# Objective: Calculate the signed Pearson correlation of each pixel between CHIRPS-GLEAM SPEI and monthly 5 km SMADI or rSMCI over Australia at five accumulation timescales, with its p value.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-04
# Inputs: CHIRPS-GLEAM SPEI files spei{01,03,06,12,24}.nc; monthly rSMCI and SMADI at 5 km, 2016 to 2022; wheatbelt boundary shapefile.
# Outputs: <store>/9_revision2/spei_signed/{smadi,rsmci}_spei_cor_signed_<m>m.tif and {smadi,rsmci}_spei_pvalue_<m>m.tif; <store>/9_revision2/tables/spei_signed_summary.csv
# Usage: Rscript scripts/analysis/step3.2_correlate_smadi_spei_signed.R
# Dependencies: R package terra

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

suppressPackageStartupMessages(library(terra))

# Input and output folders.
base_dir   <- "/scratch/dt1/yy4778/agri_drought"
spei_dir   <- "/g/data/yx97/EO_collections/CEDA/CHIRPS_GLEAM_amended"
rsmci_dir  <- file.path(base_dir, "1_multi_ci_aus", "rsmci", "monthly")
smadi_dir  <- file.path(base_dir, "1_smadi_aus_10amlocal_5km", "monthly_logScaling")
out_dir    <- file.path(base_dir, "9_revision2", "spei_signed")
tab_dir    <- file.path(base_dir, "9_revision2", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# The 0.05 degree grid of Australia, the study months and the wheatbelt polygon.
aus_5km   <- rast(ext(112, 154, -45, -10), res = 0.05, crs = "EPSG:4326")
months    <- seq(as.Date("2016-01-01"), as.Date("2022-12-01"), by = "month")
days      <- seq(as.Date("2016-01-01"), as.Date("2022-12-31"), by = "day")
wheatbelt <- vect("/g/data/yx97/aus_bounds/grainbelt_bound/joined_belt.shp")
if (!same.crs(wheatbelt, aus_5km)) {
  wheatbelt <- project(wheatbelt, crs(aus_5km))
}

# Monthly condition index and SMADI as matrices with one row per pixel.
rsmci_stk <- rast(file.path(rsmci_dir, format(months, "%Y%m01_rSMCI_SMAP_monthly_5km.nc")))
rsmci_stk <- project(rsmci_stk, aus_5km, method = "near")
smadi_stk <- rast(file.path(smadi_dir, format(months, "%Y%m01_SMADI_SMAP+Himawari+MODIS_monthly_5km_logScaling.nc")))
smadi_stk <- project(smadi_stk, aus_5km, method = "near")

rsmci_mat <- values(rsmci_stk, mat = TRUE)
smadi_mat <- values(smadi_stk, mat = TRUE)

# Pearson correlation of each row over the months present in both series, with a two-sided t test.
# This is much faster than a loop over pixels.
row_cor <- function(x, y) {
  ok  <- is.finite(x) & is.finite(y)
  n   <- rowSums(ok)
  x0  <- ifelse(ok, x, 0)
  y0  <- ifelse(ok, y, 0)
  sx  <- rowSums(x0)
  sy  <- rowSums(y0)
  sxx <- rowSums(x0 * x0)
  syy <- rowSums(y0 * y0)
  sxy <- rowSums(x0 * y0)
  num <- n * sxy - sx * sy
  den <- sqrt((n * sxx - sx^2) * (n * syy - sy^2))
  r   <- num / den
  r[n < 3 | !is.finite(r)] <- NA
  t_stat <- r * sqrt((n - 2) / (1 - r^2))
  p_val  <- 2 * pt(-abs(t_stat), df = n - 2)
  list(r = r, p = p_val, n = n)
}

# Pixels inside the wheatbelt polygon and inside its bounding box.
aus_template  <- aus_5km
values(aus_template) <- 1
wsz_mask <- is.finite(values(mask(aus_template, wheatbelt), mat = FALSE))
wsz_bbox <- is.finite(values(extend(crop(aus_template, wheatbelt), aus_template), mat = FALSE))

# Median correlation and the fractions of negative and of significant pixels within a region.
summarise_map <- function(r, p, index_name, scale_m, region_name, region_idx) {
  rr <- r[region_idx]
  pp <- p[region_idx]
  ok <- is.finite(rr)
  data.frame(
    index             = index_name,
    spei_months       = scale_m,
    region            = region_name,
    n_pixels          = sum(ok),
    median_r          = round(median(rr[ok]), 5),
    median_abs_r      = round(median(abs(rr[ok])), 5),
    frac_negative     = round(mean(rr[ok] < 0), 5),
    frac_neg_sig      = round(mean(rr[ok] < 0 & pp[ok] < 0.05), 5),
    frac_pos_sig      = round(mean(rr[ok] > 0 & pp[ok] < 0.05), 5)
  )
}

rows <- list()
all_idx <- rep(TRUE, ncell(aus_5km))

# Correlate both indices with SPEI at each timescale, keeping the sign.
for (scale_m in c(1, 3, 6, 12, 24)) {
  cat("SPEI timescale", scale_m, "\n")
  spei_stk <- rast(file.path(spei_dir, sprintf("spei%02d.nc", scale_m)))
  toi_idx  <- which(as.Date(time(spei_stk)) %in% days)
  spei_aus <- crop(spei_stk[[toi_idx]], ext(112, 154, -45, -10))
  spei_aus <- project(spei_aus, aus_5km, method = "near")
  spei_mat <- values(spei_aus, mat = TRUE)
  stopifnot(ncol(spei_mat) == ncol(smadi_mat))

  for (index_name in c("smadi", "rsmci")) {
    index_mat <- if (index_name == "smadi") {
      smadi_mat
    } else {
      rsmci_mat
    }
    res       <- row_cor(spei_mat, index_mat)
    r_rast    <- aus_5km
    p_rast    <- aus_5km
    values(r_rast) <- res$r
    values(p_rast) <- res$p
    writeRaster(r_rast, file.path(out_dir, sprintf("%s_spei_cor_signed_%dm.tif", index_name, scale_m)), overwrite = TRUE)
    writeRaster(p_rast, file.path(out_dir, sprintf("%s_spei_pvalue_%dm.tif", index_name, scale_m)), overwrite = TRUE)
    rows[[length(rows) + 1]] <- summarise_map(res$r, res$p, index_name, scale_m, "AUS", all_idx)
    rows[[length(rows) + 1]] <- summarise_map(res$r, res$p, index_name, scale_m, "WSZ_polygon", wsz_mask)
    rows[[length(rows) + 1]] <- summarise_map(res$r, res$p, index_name, scale_m, "WSZ_bounding_box", wsz_bbox)
  }
}

# Write the regional summary.
summary_df <- do.call(rbind, rows)
write.csv(summary_df, file.path(tab_dir, "spei_signed_summary.csv"), row.names = FALSE)
print(summary_df)
