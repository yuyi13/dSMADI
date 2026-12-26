#!/usr/bin/env Rscript
# Script: step5.2_decompose_dsmadi_tiles.R
# Objective: Decompose the variance of the weekly 100 m dSMADI of each pixel of the 12 tower tiles into the relative importance of rSMCI, rTCI and lagged VCI.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-08-25
# Inputs: Site table; weekly 100 m dSMADI, rSMCI (S-GRAFS), rTCI and VCI (ubESTARFM) of each tile; functions/rel_imp_deterministic.R (sourced from its original path).
# Outputs: <store>/5_spatial_stats/relative_imp_local_fast/grafs_weekly/ NetCDF files of three methods and test tables.
# Usage: Rscript scripts/analysis/step5.2_decompose_dsmadi_tiles.R
# Dependencies: R packages terra, ncdf4, lubridate, stringr, foreach, doParallel

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

library(terra)
library(lubridate)
library(stringr)
library(foreach)
library(doParallel)

# The decomposition of one pixel.
source("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/functions/rel_imp_deterministic.R")

# Process the sites in parallel.
cl <- makeCluster(12)
registerDoParallel(cl)

# Site table.
site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

# Weekly dates.
DOI <- seq(as.Date("2016-01-01"), as.Date("2023-12-31"), by = 7)

# Weekly inputs and the output folder.
path2smadi <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/S-GRAFS/weekly/ubestarfm/"
path2ci    <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_multi_ci_local/"
out_path   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/5_spatial_stats/relative_imp_local_fast/grafs_weekly/"

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}

# Wrappers that return three missing values when the decomposition of a pixel fails.
process_taylor <- function(combined_ts) {
  out <- tryCatch(
    {
      result <- rel_imp_deterministic(combined_ts, method = "taylor")
      as.numeric(result)
    },
    error = function(e) {
      rep(NA_real_, 3)
    }
  )
  return(out)
}

process_sobol <- function(combined_ts) {
  out <- tryCatch(
    {
      result <- rel_imp_deterministic(combined_ts, method = "sobol")
      as.numeric(result)
    },
    error = function(e) {
      rep(NA_real_, 3)
    }
  )
  return(out)
}

process_shapley <- function(combined_ts) {
  out <- tryCatch(
    {
      result <- rel_imp_deterministic(combined_ts, method = "shapley")
      as.numeric(result)
    },
    error = function(e) {
      rep(NA_real_, 3)
    }
  )
  return(out)
}

# Decompose one tile.
foreach (i = seq_len(nrow(site_df)),
  .packages = c("terra", "ncdf4", "stringr"),
  .export = c("process_taylor", "process_sobol", "process_shapley")) %dopar% {
  # Each worker needs its own copy of the function.
  source("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/functions/rel_imp_deterministic.R")

  sitename <- site_df$sitename[i]
  print(paste0("Processing site: ", sitename))

  # Folders of the site.
  path2smadi_site <- paste0(path2smadi, sitename)
  path2rsmci      <- paste0(path2ci, sitename, "/rsmci_grafs/weekly")
  path2rtci       <- paste0(path2ci, sitename, "/rtci/weekly")
  path2vci        <- paste0(path2ci, sitename, "/vci_ub/weekly")

  # Files of each variable.
  smadi_fl <- list.files(path2smadi_site, full.names = TRUE)
  rsmci_fl <- list.files(path2rsmci, full.names = TRUE)
  rtci_fl  <- list.files(path2rtci, full.names = TRUE)
  vci_fl   <- list.files(path2vci, full.names = TRUE)

  # Read the stacks and take their dates from the file names.
  smadi_stk <- rast(smadi_fl)
  time(smadi_stk) <- as.Date(str_sub(basename(smadi_fl), -11, -4), "%Y%m%d")
  rsmci_stk <- rast(rsmci_fl)
  time(rsmci_stk) <- as.Date(str_sub(basename(rsmci_fl), -11, -4), "%Y%m%d")
  rtci_stk  <- rast(rtci_fl)
  time(rtci_stk)  <- as.Date(str_sub(basename(rtci_fl), -11, -4), "%Y%m%d")
  vci_stk   <- rast(vci_fl)
  time(vci_stk)   <- as.Date(str_sub(basename(vci_fl), -11, -4), "%Y%m%d")

  # Keep the weeks of the rTCI stack.
  smadi_stk <- smadi_stk[[which(time(smadi_stk) %in% time(rtci_stk))]]
  rsmci_stk <- rsmci_stk[[which(time(rsmci_stk) %in% time(rtci_stk))]]
  vci_stk   <- vci_stk[[which(time(vci_stk) %in% time(rtci_stk))]]

  # VCI lags the other variables by two weekly layers.
  smadi_stk   <- smadi_stk[[1:(nlyr(smadi_stk) - 2)]]
  rsmci_stk   <- rsmci_stk[[1:(nlyr(rsmci_stk) - 2)]]
  rtci_stk    <- rtci_stk[[1:(nlyr(rtci_stk) - 2)]]
  vci_lag_stk <- vci_stk[[3:(nlyr(vci_stk))]]

  # Join the four series end to end.
  combined_stk <- c(smadi_stk, rsmci_stk, rtci_stk, vci_lag_stk)

  # Check the three methods at the tower pixel and save the results.
  site_lon <- site_df$lon[i]
  site_lat <- site_df$lat[i]
  site_coord <- cbind(site_lon, site_lat)

  print(paste0("  Testing single pixel extraction at site ", sitename, " (", site_lat, ", ", site_lon, ")..."))

  site_ts <- extract(combined_stk, site_coord)[, -1]  # remove ID column
  site_ts_vec <- as.numeric(site_ts)

  taylor_results  <- process_taylor(site_ts_vec)
  sobol_results   <- process_sobol(site_ts_vec)
  shapley_results <- process_shapley(site_ts_vec)

  site_test_df <- data.frame(
    sitename = sitename,
    lat = site_lat,
    lon = site_lon,
    taylor_rSMCI = taylor_results[1],
    taylor_rTCI = taylor_results[2],
    taylor_VCI = taylor_results[3],
    sobol_rSMCI = sobol_results[1],
    sobol_rTCI = sobol_results[2],
    sobol_VCI = sobol_results[3],
    shapley_rSMCI = shapley_results[1],
    shapley_rTCI = shapley_results[2],
    shapley_VCI = shapley_results[3]
  )

  write.csv(site_test_df,
    file = paste0(out_path, sitename, "_test_results.csv"),
    row.names = FALSE)

  # Method 1: Taylor decomposition
  print(paste0("  Processing Method 1: Taylor decomposition for ", sitename, "..."))

  # Method 1: Taylor series decomposition, which is the method reported in the paper.
  taylor_stk <- app(combined_stk, fun = process_taylor)
  names(taylor_stk) <- c("rSMCI_importance", "rTCI_importance", "VCI_importance")

  print(paste0("  Saving Taylor metric results for ", sitename, "..."))
  writeCDF(taylor_stk,
    filename = paste0(out_path, sitename, "_rel_imp_taylor_100m.nc"),
    varname  = "relative_importance_taylor",
    zname    = "component",
    compression = 9,
    missval  = NA,
    overwrite = TRUE)

  print(paste0("  Taylor method complete for ", sitename))

  # Method 2: Sobol indices
  print(paste0("  Processing Method 2: Sobol indices for ", sitename, "..."))

  # Method 2: Sobol first-order indices.
  sobol_stk <- app(combined_stk, fun = process_sobol)
  names(sobol_stk) <- c("rSMCI_importance", "rTCI_importance", "VCI_importance")

  print(paste0("  Saving Sobol metric results for ", sitename, "..."))
  writeCDF(sobol_stk,
    filename = paste0(out_path, sitename, "_rel_imp_sobol_100m.nc"),
    varname  = "relative_importance_sobol",
    zname    = "component",
    compression = 9,
    missval  = NA,
    overwrite = TRUE)

  print(paste0("  Sobol method complete for ", sitename))

  # Method 3: Shapley values
  print(paste0("  Processing Method 3: Shapley values for ", sitename, "..."))

  # Method 3: Shapley values.
  shapley_stk <- app(combined_stk, fun = process_shapley)
  names(shapley_stk) <- c("rSMCI_importance", "rTCI_importance", "VCI_importance")

  print(paste0("  Saving Shapley metric results for ", sitename, "..."))
  writeCDF(shapley_stk,
    filename = paste0(out_path, sitename, "_rel_imp_shapley_100m.nc"),
    varname  = "relative_importance_shapley",
    zname    = "component",
    compression = 9,
    missval  = NA,
    overwrite = TRUE)

  print(paste0("  Shapley method complete for ", sitename))
  print(paste0("  All processing completed for ", sitename))
}

# Release the workers.
stopCluster(cl)

print("Collating test results from all sites...")

# Collate the tower pixel results of all sites and print their means.
test_files <- list.files(out_path, pattern = "_test_results.csv$", full.names = TRUE)

if (length(test_files) > 0) {
  all_test_results <- do.call(rbind, lapply(test_files, read.csv))

  collated_file <- paste0(out_path, "all_sites_test_results_collated.csv")
  write.csv(all_test_results, file = collated_file, row.names = FALSE)

  print(paste0("Test results collated and saved to: ", collated_file))

  print("\nSummary of test results across all sites:")
  print("Taylor-based decomposition means:")
  print(paste("  rSMCI:", round(mean(all_test_results$taylor_rSMCI, na.rm = TRUE) * 100, 1), "%"))
  print(paste("  rTCI:",  round(mean(all_test_results$taylor_rTCI, na.rm = TRUE) * 100, 1), "%"))
  print(paste("  VCI:",   round(mean(all_test_results$taylor_VCI, na.rm = TRUE) * 100, 1), "%"))

  print("Sobol indices means:")
  print(paste("  rSMCI:", round(mean(all_test_results$sobol_rSMCI, na.rm = TRUE) * 100, 1), "%"))
  print(paste("  rTCI:",  round(mean(all_test_results$sobol_rTCI, na.rm = TRUE) * 100, 1), "%"))
  print(paste("  VCI:",   round(mean(all_test_results$sobol_VCI, na.rm = TRUE) * 100, 1), "%"))

  print("Shapley values means:")
  print(paste("  rSMCI:", round(mean(all_test_results$shapley_rSMCI, na.rm = TRUE) * 100, 1), "%"))
  print(paste("  rTCI:",  round(mean(all_test_results$shapley_rTCI, na.rm = TRUE) * 100, 1), "%"))
  print(paste("  VCI:",   round(mean(all_test_results$shapley_VCI, na.rm = TRUE) * 100, 1), "%"))
}

print("\nAll sites processed successfully!")
print(paste("Output files saved to:", out_path))
