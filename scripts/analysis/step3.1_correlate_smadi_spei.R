#!/usr/bin/env Rscript
# Script: step3.1_correlate_smadi_spei.R
# Objective: Calculate the absolute temporal correlation of monthly SMADI and of the soil moisture condition index with CHIRPS-GLEAM SPEI over Australia at timescales of 1, 3, 6, 12 and 24 months.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-08-18
# Inputs: CHIRPS-GLEAM SPEI NetCDF files; monthly rSMCI and SMADI at 5 km, 2016 to 2022.
# Outputs: <store>/5_spatial_stats/spei_cor_aus_logScaling/ GeoTIFFs.
# Usage: Rscript scripts/analysis/step3.1_correlate_smadi_spei.R
# Dependencies: R package terra

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

library(terra)

# SPEI, monthly condition index, monthly SMADI and output folders.
path2spei    <- "/datasets/work/d61-af-soilmoisture/work/EO_collections/CEDA/CHIRPS_GLEAM_amended/"
path2rsmci   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/monthly/"
path2smadi   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/monthly_logScaling/"

out_path     <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/5_spatial_stats/spei_cor_aus_logScaling/"

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}

# The 0.05 degree grid of Australia.
aus_5km      <- rast(ext(112, 154, -45, -10), res = 0.05, crs = "EPSG:4326")

# Study months and days; SPEI records are matched by date.
DOI_month    <- seq(as.Date("2016-01-01"), as.Date("2022-12-01"), by = "month")
DOI_day      <- seq(as.Date("2016-01-01"), as.Date("2022-12-31"), by = "day")

# SPEI at the five timescales.
spei_stk_1m  <- rast(paste0(path2spei, "spei01.nc"))
spei_stk_3m  <- rast(paste0(path2spei, "spei03.nc"))
spei_stk_6m  <- rast(paste0(path2spei, "spei06.nc"))
spei_stk_12m <- rast(paste0(path2spei, "spei12.nc"))
spei_stk_24m <- rast(paste0(path2spei, "spei24.nc"))

# Monthly condition index and SMADI.
rsmci_stk    <- rast(paste0(path2rsmci, format(DOI_month, "%Y%m01_rSMCI_SMAP_monthly_5km.nc")))
rsmci_stk    <- project(rsmci_stk, aus_5km, method = "near")

smadi_stk    <- rast(paste0(path2smadi, format(DOI_month, "%Y%m01_SMADI_SMAP+Himawari+MODIS_monthly_5km_logScaling.nc")))

# Temporal correlation at one pixel, for use with app(). The input vector holds the two series one
# after the other.
ts_cor <- function(ts, cor.method) {
  ts1 <- ts[1:floor(length(ts) / 2)]
  ts2 <- ts[(floor(length(ts) / 2) + 1):length(ts)]

  cor_val <- cor(ts1, ts2, use = "pairwise.complete.obs", method = cor.method)

  return(cor_val)
}

# Absolute correlation of each index with SPEI, and SMADI minus rSMCI, at each timescale.
for (m in c(1, 3, 6, 12, 24)) {

  print(paste0("Calculating correlation for ", m, "-month time scale..."))

  spei_stk  <- get(paste0("spei_stk_", m, "m"))
  toi_idx   <- which(time(spei_stk) %in% DOI_day)

  spei_toi  <- spei_stk[[toi_idx]]
  spei_aus  <- crop(spei_toi, ext(112, 154, -45, -10))

  rsmci_cor <- app(c(spei_aus, rsmci_stk), fun = ts_cor, cor.method = "pearson")
  smadi_cor <- app(c(spei_aus, smadi_stk), fun = ts_cor, cor.method = "pearson")

  rsmci_cor_abs <- abs(rsmci_cor)
  smadi_cor_abs <- abs(smadi_cor)

  cor_diff  <- smadi_cor_abs - rsmci_cor_abs

  writeRaster(rsmci_cor_abs, paste0(out_path, "rsmci_spei_cor_abs_", m, "m.tif"), overwrite = TRUE)
  writeRaster(smadi_cor_abs, paste0(out_path, "smadi_spei_cor_abs_", m, "m.tif"), overwrite = TRUE)
  writeRaster(cor_diff, paste0(out_path, "cor_abs_diff_", m, "m.tif"), overwrite = TRUE)
}
