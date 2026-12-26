#!/usr/bin/env Rscript
# Script: step2.4_correlate_components_esi_signed.R
# Objective: Calculate the signed spatial rank correlation between ECOSTRESS ESI and dSMADI or its components at Yanco, for full fields and for sub-kilometre anomalies, stratified by cropland class.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-04
# Inputs: Weekly ESI <store>/7_esi_local/weekly/Yanco; weekly dSMADI and component maps for Yanco under <store>/4_smadi_local_logScaling and <store>/4_multi_ci_local; irrigation map irrigation_clipped.tif.
# Outputs: <store>/9_revision2/tables/yanco_spatial_signed_by_component.csv and yanco_between_class_contrast.csv
# Usage: Rscript scripts/analysis/step2.4_correlate_components_esi_signed.R
# Dependencies: R package terra

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

suppressPackageStartupMessages(library(terra))

# Input and output folders.
base_dir  <- "/scratch/dt1/yy4778/agri_drought"
sitename  <- "Yanco"
esi_dir   <- file.path(base_dir, "7_esi_local", "weekly", sitename)
smadi_dir <- file.path(base_dir, "4_smadi_local_logScaling", "S-GRAFS", "weekly", "ubestarfm", sitename)
ci_dir    <- file.path(base_dir, "4_multi_ci_local", sitename)
irr_path  <- file.path(base_dir, "8_cropland_stratified_analysis", sitename, "irrigation_clipped.tif")
tab_dir   <- file.path(base_dir, "9_revision2", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# A week needs ESI over 66 per cent of the tile and a correlation needs 30 pixels. Sub-kilometre
# anomalies are taken about blocks of 10 pixels.
MIN_VALID_FRACTION <- 0.66
MIN_PIXELS         <- 30
BLOCK_FACTOR       <- 10
CIA_EXTENT         <- ext(146.07, 146.11, -34.74, -34.70)
ZOOM_EXTENT        <- ext(146.05, 146.15, -34.75, -34.65)
CLASS_LABELS       <- c("1" = "non_crop", "2" = "irrigated", "3" = "rainfed")

# Weekly ESI maps and their dates.
esi_files <- list.files(esi_dir, pattern = "\\.tif$", full.names = TRUE)
esi_dates <- as.Date(regmatches(basename(esi_files), regexpr("[0-9]{8}", basename(esi_files))), "%Y%m%d")

# The 100 m dSMADI grid, the irrigation classes and the masks of the two zoom windows.
template <- rast(file.path(smadi_dir, "SMADI_ubESTARFM_weekly_100m_20180803.nc"))
template <- template[[1]]
irr      <- project(rast(irr_path), template, method = "near")
irr_vals <- values(irr, mat = FALSE)
cia_mask  <- is.finite(values(extend(crop(template * 0 + 1, CIA_EXTENT), template), mat = FALSE))
zoom_mask <- is.finite(values(extend(crop(template * 0 + 1, ZOOM_EXTENT), template), mat = FALSE))

# Pixel selection of each analysis region: the full tile (YNC), a 10 x 10 km window and the 4 x 4 km
# Coleambally Irrigation Area (CIA).
region_index <- function(region, n) {
  if (region == "YNC") {
    return(rep(TRUE, n))
  }
  if (region == "ZOOM") {
    zoom_mask
  } else {
    cia_mask
  }
}
REGIONS <- c("YNC", "ZOOM", "CIA")

# Read one weekly layer on the common 100 m grid.
read_layer <- function(file_path) {
  if (!file.exists(file_path)) {
    return(NULL)
  }
  r <- rast(file_path)[[1]]
  if (!compareGeom(r, template, stopOnError = FALSE)) {
    r <- project(r, template, method = "near")
  }
  r
}

# Remove the mean of each 1 km block so that only sub-kilometre structure remains.
subkm_anomaly <- function(r) {
  block_mean <- aggregate(r, fact = BLOCK_FACTOR, fun = "mean", na.rm = TRUE)
  r - disagg(block_mean, fact = BLOCK_FACTOR, method = "near")
}

# Signed Spearman correlation with the number of pixels.
spearman_signed <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < MIN_PIXELS) {
    return(c(n = sum(ok), rho = NA_real_))
  }
  c(n = sum(ok), rho = suppressWarnings(cor(x[ok], y[ok], method = "spearman")))
}

cor_rows      <- list()
contrast_rows <- list()

# Correlate every week that has enough ESI and all four layers; the vegetation index is taken 14
# days later.
for (k in seq_along(esi_files)) {
  week_date <- esi_dates[k]
  esi       <- read_layer(esi_files[k])
  esi_vals  <- values(esi, mat = FALSE)
  if (mean(is.finite(esi_vals)) < MIN_VALID_FRACTION) {
    next
  }
  stamp     <- format(week_date, "%Y%m%d")
  lag_stamp <- format(week_date + 14, "%Y%m%d")
  layers <- list(
    dsmadi = read_layer(file.path(smadi_dir, paste0("SMADI_ubESTARFM_weekly_100m_", stamp, ".nc"))),
    rsmci  = read_layer(file.path(ci_dir, "rsmci_grafs", "weekly", paste0("rSMCI_S-GRAFS_100m_", stamp, ".nc"))),
    rtci   = read_layer(file.path(ci_dir, "rtci", "weekly", paste0("rTCI_ubESTARFM_100m_", stamp, ".nc"))),
    vcilag = read_layer(file.path(ci_dir, "vci_ub", "weekly", paste0("VCI_ubESTARFM_100m_", lag_stamp, ".nc")))
  )
  if (any(vapply(layers, is.null, logical(1)))) {
    next
  }
  cat(format(Sys.time(), "%H:%M:%S"), stamp, "\n")

  esi_anom_vals <- values(subkm_anomaly(esi), mat = FALSE)

  # Correlations of each layer by region and cropland class.
  for (var_name in names(layers)) {
    full_vals <- values(layers[[var_name]], mat = FALSE)
    anom_vals <- values(subkm_anomaly(layers[[var_name]]), mat = FALSE)
    for (region in REGIONS) {
      region_idx <- region_index(region, length(full_vals))
      for (cls in c(names(CLASS_LABELS), "all")) {
        class_idx <- if (cls == "all") {
          is.finite(irr_vals)
        } else {
          irr_vals == as.numeric(cls)
        }
        idx       <- which(region_idx & class_idx)
        full_res  <- spearman_signed(full_vals[idx], esi_vals[idx])
        anom_res  <- spearman_signed(anom_vals[idx], esi_anom_vals[idx])
        cor_rows[[length(cor_rows) + 1]] <- data.frame(
          date        = week_date,
          region      = region,
          class_label = if (cls == "all") {
            "all"
          } else {
            CLASS_LABELS[[cls]]
          },
          variable    = var_name,
          n_full      = full_res[["n"]],
          rho_full    = round(full_res[["rho"]], 4),
          n_subkm     = anom_res[["n"]],
          rho_subkm   = round(anom_res[["rho"]], 4),
          sd_subkm    = round(sd(anom_vals[idx], na.rm = TRUE), 5)
        )
      }
    }
  }

  # Between-class contrast (irrigated minus rainfed class means) for dSMADI and ESI.
  dsmadi_vals <- values(layers$dsmadi, mat = FALSE)
  for (region in REGIONS) {
    region_idx <- region_index(region, length(dsmadi_vals))
    both_ok    <- is.finite(dsmadi_vals) & is.finite(esi_vals) & region_idx
    irrigated  <- both_ok & irr_vals == 2
    rainfed    <- both_ok & irr_vals == 3
    if (sum(irrigated, na.rm = TRUE) >= MIN_PIXELS && sum(rainfed, na.rm = TRUE) >= MIN_PIXELS) {
      contrast_rows[[length(contrast_rows) + 1]] <- data.frame(
        date            = week_date,
        region          = region,
        n_irrigated     = sum(irrigated, na.rm = TRUE),
        n_rainfed       = sum(rainfed, na.rm = TRUE),
        dsmadi_contrast = round(mean(dsmadi_vals[which(irrigated)]) - mean(dsmadi_vals[which(rainfed)]), 4),
        esi_contrast    = round(mean(esi_vals[which(irrigated)]) - mean(esi_vals[which(rainfed)]), 4)
      )
    }
  }
}

# Write both tables.
write.csv(do.call(rbind, cor_rows), file.path(tab_dir, "yanco_spatial_signed_by_component.csv"), row.names = FALSE)
write.csv(do.call(rbind, contrast_rows), file.path(tab_dir, "yanco_between_class_contrast.csv"), row.names = FALSE)
cat("Done\n")
