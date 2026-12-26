#!/usr/bin/env Rscript
# Script: step5.3_decompose_with_common_soil_moisture.R
# Objective: Repeat the Taylor series variance decomposition at the tower pixels with common soil moisture products and spatial supports, and stratify the 100 m and 5 km decomposition maps by land cover.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-04
# Inputs: <store>/9_revision2/configs/ (step 7.1); decomposition maps of steps 5.1 and 5.2 under <store>/5_spatial_stats; ESA WorldCover rasters; wheatbelt boundary shapefile.
# Outputs: <store>/9_revision2/tables/{decomposition_common_sm,decomposition_landcover_100m,decomposition_landcover_5km}.csv
# Usage: Rscript scripts/analysis/step5.3_decompose_with_common_soil_moisture.R
# Dependencies: R package terra; functions/r2_common.R

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

suppressPackageStartupMessages(library(terra))

# Shared settings and functions.
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "functions", "r2_common.R"))

config_dir <- file.path(R2_DIR, "configs")

# Names of the WorldCover classes.
WORLDCOVER_LABELS <- c("10" = "Tree cover", "20" = "Shrubland", "30" = "Grassland", "40" = "Cropland",
  "50" = "Built-up", "60" = "Bare or sparse", "80" = "Water", "90" = "Wetland")

# Component triplets (rSMCI, rTCI, lagged VCI) of each configuration.
TRIPLETS <- list(
  "5 km, SMAP (published)"         = c("rsmci_5km", "rtci_5km", "vcilag_5km"),
  "5 km, S-GRAFS"                  = c("rsmci_grafs5km", "rtci_5km", "vcilag_5km"),
  "5 km support, fused, S-GRAFS"   = c("rsmci_grafs5km", "rtci_fused5km", "vcilag_fused5km"),
  "100 m, SMAP"                    = c("rsmci_smap100m", "rtci_100m", "vcilag_100m"),
  "100 m, S-GRAFS (published)"     = c("rsmci_100m", "rtci_100m", "vcilag_100m"),
  "Tower (in-situ SM and LST)"     = c("rsmci_tower", "rtci_tower", "vcilag_tower_shared")
)

# Decomposition of the weekly series of each site and configuration.
rows <- list()
for (i in seq_len(nrow(SITE_TABLE))) {
  sitename <- SITE_TABLE$sitename[i]
  siteid   <- SITE_TABLE$siteid[i]
  w <- read.csv(file.path(config_dir, paste0(sitename, "_weekly.csv")))
  for (config_name in names(TRIPLETS)) {
    cols <- TRIPLETS[[config_name]]
    imp  <- taylor_importance(w[[cols[1]]], w[[cols[2]]], w[[cols[3]]])
    rows[[length(rows) + 1]] <- data.frame(
      siteid = siteid, config = config_name, n_weeks = imp[["n"]],
      rsmci = round(imp[["rsmci"]], 3), rtci = round(imp[["rtci"]], 3), vcilag = round(imp[["vcilag"]], 3)
    )
  }

  # The tower decomposition of Fig. 16 of the paper uses daily series; it is repeated here as a
  # check.
  d   <- read.csv(file.path(config_dir, paste0(sitename, "_daily.csv")))
  imp <- taylor_importance(d$rsmci_tower, d$rtci_tower, d$vcilag_tower_shared)
  rows[[length(rows) + 1]] <- data.frame(
    siteid = siteid, config = "Tower, daily series (as published)", n_weeks = imp[["n"]],
    rsmci = round(imp[["rsmci"]], 3), rtci = round(imp[["rtci"]], 3), vcilag = round(imp[["vcilag"]], 3)
  )
}
write.csv(do.call(rbind, rows), file.path(TABLE_DIR, "decomposition_common_sm.csv"), row.names = FALSE)

# Median relative importance by land cover in the 100 m maps.
lc_100m  <- rast("/g/data/yx97/EO_collections/ESA/WorldCover/ESA_WorldCover_100m_v200.tif")
lc_rows  <- list()
for (i in seq_len(nrow(SITE_TABLE))) {
  sitename <- SITE_TABLE$sitename[i]
  siteid   <- SITE_TABLE$siteid[i]
  imp_path <- file.path(BASE_DIR, "5_spatial_stats", "relative_imp_local_fast", "grafs_weekly", paste0(sitename, "_rel_imp_taylor_100m.nc"))
  if (!file.exists(imp_path)) {
    next
  }
  imp     <- rast(imp_path)
  lc_site <- project(crop(lc_100m, ext(imp) + 0.01), imp[[1]], method = "near")
  lc_vals <- values(lc_site, mat = FALSE)
  imp_mat <- values(imp, mat = TRUE)
  for (cls in names(WORLDCOVER_LABELS)) {
    sel <- which(lc_vals == as.numeric(cls) & is.finite(imp_mat[, 1]))
    if (length(sel) < 500) {
      next
    }
    lc_rows[[length(lc_rows) + 1]] <- data.frame(
      siteid = siteid, landcover = WORLDCOVER_LABELS[[cls]], n_pixels = length(sel),
      frac_of_tile = round(length(sel) / sum(is.finite(imp_mat[, 1])), 3),
      rsmci_median = round(median(imp_mat[sel, 1], na.rm = TRUE), 3),
      rtci_median = round(median(imp_mat[sel, 2], na.rm = TRUE), 3),
      vcilag_median = round(median(imp_mat[sel, 3], na.rm = TRUE), 3),
      vcilag_iqr = round(IQR(imp_mat[sel, 3], na.rm = TRUE), 3)
    )
  }
}
write.csv(do.call(rbind, lc_rows), file.path(TABLE_DIR, "decomposition_landcover_100m.csv"), row.names = FALSE)

# The same for the 5 km continental map, over Australia and the wheatbelt.
aus_path <- file.path(BASE_DIR, "5_spatial_stats", "relative_imp_aus", "rel_imp_taylor_aus_weekly_5km.nc")
if (file.exists(aus_path)) {
  imp_aus  <- rast(aus_path)
  lc_1km   <- rast("/g/data/yx97/EO_collections/ESA/WorldCover/ESA_WorldCover_1km_v200.tif")
  lc_crop  <- crop(lc_1km, ext(imp_aus) + 0.1)
  lc_fine  <- project(lc_crop, disagg(imp_aus[[1]], fact = 5), method = "near")
  lc_mode  <- aggregate(lc_fine, fact = 5, fun = "modal", na.rm = TRUE)

  # Share of the modal class within each 5 km cell, to identify cells of one land cover.
  purity   <- aggregate(lc_fine == disagg(lc_mode, fact = 5, method = "near"), fact = 5, fun = "mean", na.rm = TRUE)
  wheatbelt <- vect("/g/data/yx97/aus_bounds/grainbelt_bound/joined_belt.shp")
  if (!same.crs(wheatbelt, imp_aus)) {
    wheatbelt <- project(wheatbelt, crs(imp_aus))
  }
  in_wsz   <- is.finite(values(mask(lc_mode, wheatbelt), mat = FALSE))
  lc_vals  <- values(lc_mode, mat = FALSE)
  pur_vals <- values(purity, mat = FALSE)
  imp_mat  <- values(imp_aus, mat = TRUE)
  aus_rows <- list()
  for (region in c("AUS", "WSZ")) {
    region_idx <- if (region == "AUS") {
      rep(TRUE, length(lc_vals))
    } else {
      in_wsz
    }
    for (cls in names(WORLDCOVER_LABELS)) {
      sel <- which(region_idx & lc_vals == as.numeric(cls) & is.finite(imp_mat[, 1]))
      if (length(sel) < 100) {
        next
      }
      aus_rows[[length(aus_rows) + 1]] <- data.frame(
        region = region, landcover = WORLDCOVER_LABELS[[cls]], n_pixels = length(sel),
        purity_median = round(median(pur_vals[sel], na.rm = TRUE), 2),
        rsmci_median = round(median(imp_mat[sel, 1], na.rm = TRUE), 3),
        rtci_median = round(median(imp_mat[sel, 2], na.rm = TRUE), 3),
        vcilag_median = round(median(imp_mat[sel, 3], na.rm = TRUE), 3)
      )
    }
  }
  write.csv(do.call(rbind, aus_rows), file.path(TABLE_DIR, "decomposition_landcover_5km.csv"), row.names = FALSE)
}
cat("Done\n")
