#!/usr/bin/env Rscript
# Script: step5.1_decompose_smadi_australia.R
# Objective: Decompose the variance of the weekly 5 km SMADI of each Australian pixel into the relative importance of rSMCI, rTCI and lagged VCI.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2025-08-25
# Inputs: Weekly 5 km SMADI, rSMCI, rTCI and VCI, 2016 to 2023; functions/rel_imp_deterministic.R (sourced from its original path).
# Outputs: <store>/5_spatial_stats/relative_imp_aus_fast/rel_imp_{taylor,sobol,shapley}_aus_weekly_5km.nc
# Usage: Rscript scripts/analysis/step5.1_decompose_smadi_australia.R
# Dependencies: R packages terra, lubridate

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

library(terra)
library(lubridate)

# Weekly inputs and the output folder.
path2smadi <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/weekly_logScaling/"
path2rsmci <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/weekly/"
path2rtci  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/weekly/"
path2vci   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/weekly/"
out_path   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/5_spatial_stats/relative_imp_aus_fast/"

if (!dir.exists(out_path)) {
  dir.create(out_path, recursive = TRUE)
}

# The decomposition of one pixel.
source("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/functions/rel_imp_deterministic.R")

# Weekly dates.
DOI <- seq(as.Date("2016-01-01"), as.Date("2023-12-31"), by = 7)

# Input files. VCI is taken 14 days after the other variables.
smadi_fl    <- paste0(path2smadi, format(DOI, "%Y%m%d_SMADI_SMAP+Himawari+MODIS_weekly_5km_logScaling.nc"))
rsmci_fl    <- paste0(path2rsmci, format(DOI, "%Y%m%d_rSMCI_SMAP_weekly_5km.nc"))
rtci_fl     <- paste0(path2rtci, format(DOI, "%Y%m%d_rTCI_Himawari_weekly_5km.nc"))
vci_lag_fl  <- paste0(path2vci, format(DOI + 14, "%Y%m%d_VCI_MODIS_weekly_5km.nc"))

# An empty 0.05 degree raster stands in for missing weeks.
aus_5km <- rast(ext(112, 154, -45, -10), res = 0.05, crs = "EPSG:4326")
aus_5km[] <- NA

# Write it into the input folders wherever a week is missing.
for (k in seq_along(DOI)) {
  if (!file.exists(smadi_fl[k])) {
    writeRaster(aus_5km, filename = smadi_fl[k], overwrite = TRUE)
  }
  if (!file.exists(rsmci_fl[k])) {
    writeRaster(aus_5km, filename = rsmci_fl[k], overwrite = TRUE)
  }
  if (!file.exists(rtci_fl[k])) {
    writeRaster(aus_5km, filename = rtci_fl[k], overwrite = TRUE)
  }
  if (!file.exists(vci_lag_fl[k])) {
    writeRaster(aus_5km, filename = vci_lag_fl[k], overwrite = TRUE)
  }
}

# Load the four stacks.
smadi_stk   <- rast(smadi_fl)
rsmci_stk   <- rast(rsmci_fl)
rtci_stk    <- rast(rtci_fl)
vci_lag_stk <- rast(vci_lag_fl)

# Check the decomposition at one test pixel (longitude, latitude) before the continental run.
test_coord <- cbind(146.2907, -34.9893)  # lon, lat

print("Extracting time series at test location...")
smadi_test <- extract(smadi_stk, test_coord)[, -1]  # remove ID column
rsmci_test <- extract(rsmci_stk, test_coord)[, -1]
rtci_test  <- extract(rtci_stk, test_coord)[, -1]
vci_test   <- extract(vci_lag_stk, test_coord)[, -1]

test_ts <- c(as.numeric(smadi_test),
  as.numeric(rsmci_test),
  as.numeric(rtci_test),
  as.numeric(vci_test))

print("Calculating relative importance...")
test_result <- rel_imp_deterministic(test_ts)

print("Results for test location (-34.9893, 146.2907):")
print("\nTaylor-based decomposition:")
print(paste("  rSMCI importance:", round(test_result$taylor[1] * 100, 1), "%"))
print(paste("  rTCI importance:",  round(test_result$taylor[2] * 100, 1), "%"))
print(paste("  VCI importance:",   round(test_result$taylor[3] * 100, 1), "%"))

print("\nSobol indices:")
print(paste("  rSMCI importance:", round(test_result$sobol[1] * 100, 1), "%"))
print(paste("  rTCI importance:",  round(test_result$sobol[2] * 100, 1), "%"))
print(paste("  VCI importance:",   round(test_result$sobol[3] * 100, 1), "%"))

print("\nShapley values:")
print(paste("  rSMCI importance:", round(test_result$shapley[1] * 100, 1), "%"))
print(paste("  rTCI importance:",  round(test_result$shapley[2] * 100, 1), "%"))
print(paste("  VCI importance:",   round(test_result$shapley[3] * 100, 1), "%"))

print("Processing continental scale...")

# The four series are joined end to end, which is the input that the function expects.
combined_stk <- c(smadi_stk, rsmci_stk, rtci_stk, vci_lag_stk)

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

print("Processing Method 1: Taylor-based decomposition...")

# Method 1: Taylor series decomposition, which is the method reported in the paper.
taylor_stk <- app(combined_stk, fun = process_taylor)
names(taylor_stk) <- c("rSMCI_importance", "rTCI_importance", "VCI_importance")

print("Saving Taylor metric results...")
writeCDF(taylor_stk,
  filename = paste0(out_path, "rel_imp_taylor_aus_weekly_5km.nc"),
  varname  = "relative_importance_taylor",
  zname    = "component",
  compression = 9,
  missval  = NA,
  overwrite = TRUE)

print("Taylor method complete!")

print("Processing Method 2: Sobol indices...")

# Method 2: Sobol first-order indices.
sobol_stk <- app(combined_stk, fun = process_sobol)
names(sobol_stk) <- c("rSMCI_importance", "rTCI_importance", "VCI_importance")

print("Saving Sobol metric results...")
writeCDF(sobol_stk,
  filename = paste0(out_path, "rel_imp_sobol_aus_weekly_5km.nc"),
  varname  = "relative_importance_sobol",
  zname    = "component",
  compression = 9,
  missval  = NA,
  overwrite = TRUE)

print("Sobol method complete!")

print("Processing Method 3: Shapley values...")

# Method 3: Shapley values.
shapley_stk <- app(combined_stk, fun = process_shapley)
names(shapley_stk) <- c("rSMCI_importance", "rTCI_importance", "VCI_importance")

print("Saving Shapley metric results...")
writeCDF(shapley_stk,
  filename = paste0(out_path, "rel_imp_shapley_aus_weekly_5km.nc"),
  varname  = "relative_importance_shapley",
  zname    = "component",
  compression = 9,
  missval  = NA,
  overwrite = TRUE)

print("Shapley method complete!")

print("All processing complete! Three NetCDF files created:")
print(paste("  1.", paste0(out_path, "rel_imp_taylor_aus_weekly_5km.nc")))
print(paste("  2.", paste0(out_path, "rel_imp_sobol_aus_weekly_5km.nc")))
print(paste("  3.", paste0(out_path, "rel_imp_shapley_aus_weekly_5km.nc")))
