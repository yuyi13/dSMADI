#!/usr/bin/env Rscript
# Script: step8.3_compare_northern_components.R
# Objective: Compare the 5 km and 100 m SMADI components with tower counterparts at the three northern-hemisphere cropland sites and summarise the land cover within each 5 km cell.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-04
# Last updated: 2026-12-25
# Inputs: Daily 5 km and 100 m index folders, tower index tables and ESA WorldCover 2021 rasters of the northern sites, from the global pipeline (pipeline/global/) with its site table config/sites.csv.
# Outputs: <store>/9_revision2/tables/northern_{components,landcover_5km}_<site>.csv and their combined versions; <store>/9_revision2/tower_series/northern_<site>_daily.csv
# Usage: Rscript scripts/analysis/step8.3_compare_northern_components.R <site_index 1-3>, then with the argument combine; the argument summarise recomputes the component table from the stored daily series
# Dependencies: R package terra; functions/r2_common.R

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

suppressPackageStartupMessages(library(terra))

# Shared settings and functions.
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "functions", "r2_common.R"))

# Input folders, northern sites and the variables that are compared.
global_dir <- "/scratch/dt1/yy4778/agri_drought_from_os22/global"
result_dir <- file.path(BASE_DIR, "global_transferability")
sites      <- read.csv(file.path(script_dir, "..", "..", "pipeline", "global", "config", "sites.csv"))
sites      <- sites[sites$site_id %in% c("CH-Oe2", "US-Mo3", "CN-Dmn"), ]
variables  <- c("rsmci", "rtci", "vci_lagged", "smadi_log")

# Names of the WorldCover classes.
WORLDCOVER_LABELS <- c("10" = "Tree cover", "20" = "Shrubland", "30" = "Grassland", "40" = "Cropland",
  "50" = "Built-up", "60" = "Bare or sparse", "80" = "Water", "90" = "Wetland")

# Daily series at the tower from a folder tree of dated GeoTIFFs.
extract_series <- function(dir_path, xy) {
  files <- list.files(dir_path, pattern = "\\.tif$", recursive = TRUE, full.names = TRUE)
  if (length(files) == 0) {
    return(data.frame(date = as.Date(character(0)), value = numeric(0)))
  }
  stamps <- regmatches(basename(files), regexpr("[0-9]{8}", basename(files)))
  vals   <- vapply(files, function(f) {
    v <- try(terra::extract(rast(f)[[1]], xy), silent = TRUE)
    if (inherits(v, "try-error")) {
      NA_real_
    } else {
      as.numeric(v[1, 1])
    }
  }, numeric(1))
  data.frame(date = as.Date(stamps, "%Y%m%d"), value = vals)
}

# Weekly medians on Monday-based weeks, and correlations on the weeks in which the tower, 5 km and
# 100 m indices are all available. This is the sample of Fig. 18 of the paper
# (pipeline/global/step6.1_evaluate_at_towers.R), so the rows of the full index reproduce
# the correlations printed in that figure.
component_rows <- function(daily, site_id) {
  week_id <- daily$date - (as.integer(format(daily$date, "%u")) - 1)
  cols    <- setdiff(names(daily), "date")
  weekly  <- as.data.frame(lapply(cols, function(col) as.numeric(tapply(daily[[col]], week_id, median_na))))
  names(weekly) <- cols
  shared  <- complete.cases(weekly$smadi_log_tower, weekly$smadi_log_moderate, weekly$smadi_log_highres)
  pearson <- function(x, y, ok) if (sum(ok) >= 10 && sd(x[ok]) > 0 && sd(y[ok]) > 0) {
    round(cor(x[ok], y[ok]), 4)
  } else {
    NA
  }
  rows <- list()
  for (v in variables) {
    tower    <- weekly[[paste0(v, "_tower")]]
    moderate <- weekly[[paste0(v, "_moderate")]]
    highres  <- weekly[[paste0(v, "_highres")]]
    ok       <- shared & is.finite(tower) & is.finite(moderate) & is.finite(highres)
    rows[[length(rows) + 1]] <- data.frame(
      site_id = site_id, variable = v, scale = c("moderate", "highres", "moderate_vs_highres"), n_weeks = sum(ok),
      pearson = c(pearson(moderate, tower, ok), pearson(highres, tower, ok), pearson(moderate, highres, ok))
    )
  }
  do.call(rbind, rows)
}

# The first argument selects one of three modes: summarise, combine or a site index.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1 && args[1] == "summarise") {
  parts <- lapply(sites$site_id, function(id) {
    daily <- read.csv(file.path(SERIES_DIR, paste0("northern_", id, "_daily.csv")))
    daily$date <- as.Date(daily$date)
    component_rows(daily, id)
  })
  out <- do.call(rbind, parts)
  write.csv(out, file.path(TABLE_DIR, "northern_components.csv"), row.names = FALSE)
  print(out, row.names = FALSE)
  quit(save = "no")
}
if (length(args) >= 1 && args[1] == "combine") {
  for (stem in c("northern_components", "northern_landcover_5km")) {
    parts <- lapply(sites$site_id, function(id) read.csv(file.path(TABLE_DIR, paste0(stem, "_", id, ".csv"))))
    write.csv(do.call(rbind, parts), file.path(TABLE_DIR, paste0(stem, ".csv")), row.names = FALSE)
  }
  quit(save = "no")
}

# Without an argument, every site is processed.
site_indices <- if (length(args) >= 1) {
  as.integer(args[1])
} else {
  seq_len(nrow(sites))
}

comp_rows <- list()
lc_rows   <- list()

# Extract the series of each site and compare them.
for (i in site_indices) {
  site_id <- sites$site_id[i]
  xy      <- cbind(sites$lon[i], sites$lat[i])
  cat("Processing", site_id, "\n")
  tower <- read.csv(file.path(result_dir, "tower", paste0("tower_smadi_modis_", site_id, ".csv")))
  daily <- data.frame(date = as.Date(tower$date), rsmci_tower = tower$rsmci, rtci_tower = tower$rtci,
    vci_lagged_tower = tower$vci_lagged, smadi_log_tower = tower$smadi_log)

  # The eight variable-by-scale series are extracted in parallel.
  jobs <- expand.grid(v = variables, scale_name = c("moderate", "highres"), stringsAsFactors = FALSE)
  series <- parallel::mclapply(seq_len(nrow(jobs)), function(j) {
    root <- if (jobs$scale_name[j] == "moderate") {
      file.path(global_dir, "indices", "moderate", "modis", site_id)
    } else {
      file.path(global_dir, "indices", "highres", "gapfilled", "modis", site_id)
    }
    s <- extract_series(file.path(root, jobs$v[j]), xy)
    names(s)[2] <- paste0(jobs$v[j], "_", jobs$scale_name[j])
    s
  }, mc.cores = 4)
  for (s in series) {
    daily <- merge(daily, s, by = "date", all.x = TRUE)
  }
  daily <- daily[order(daily$date), ]
  write.csv(daily, file.path(SERIES_DIR, paste0("northern_", site_id, "_daily.csv")), row.names = FALSE)

  comp_rows[[length(comp_rows) + 1]] <- component_rows(daily, site_id)

  # Land cover within the 0.05 degree cell that contains the tower.
  lc_path <- file.path(result_dir, "reference", "esa_worldcover_2021", paste0("worldcover_v200_2021_", site_id, "_0p001.tif"))
  if (file.exists(lc_path)) {
    lc    <- rast(lc_path)
    x0    <- floor(sites$lon[i] / 0.05) * 0.05
    y0    <- floor(sites$lat[i] / 0.05) * 0.05
    cell  <- crop(lc, ext(x0, x0 + 0.05, y0, y0 + 0.05))
    vals  <- values(cell, mat = FALSE)
    vals  <- vals[is.finite(vals)]
    tab   <- table(vals)
    tower_class <- as.numeric(terra::extract(lc, xy)[1, 1])
    for (cls in names(tab)) {
      lc_rows[[length(lc_rows) + 1]] <- data.frame(
        site_id = site_id, landcover = if (cls %in% names(WORLDCOVER_LABELS)) {
          WORLDCOVER_LABELS[[cls]]
        } else {
          cls
        },
        fraction = round(as.numeric(tab[[cls]]) / length(vals), 3),
        tower_pixel_class = if (as.character(tower_class) %in% names(WORLDCOVER_LABELS)) {
          WORLDCOVER_LABELS[[as.character(tower_class)]]
        } else {
          as.character(tower_class)
        }
      )
    }
  }
}

# Write the tables, with the site name when only one site was run.
suffix <- if (length(site_indices) == 1) {
  paste0("_", sites$site_id[site_indices])
} else {
  ""
}
write.csv(do.call(rbind, comp_rows), file.path(TABLE_DIR, paste0("northern_components", suffix, ".csv")), row.names = FALSE)
write.csv(do.call(rbind, lc_rows), file.path(TABLE_DIR, paste0("northern_landcover_5km", suffix, ".csv")), row.names = FALSE)
cat("Done\n")
