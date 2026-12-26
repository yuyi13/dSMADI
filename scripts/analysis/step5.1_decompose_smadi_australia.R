#!/usr/bin/env Rscript
# Script: 8_relative_imp_aus.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 8_relative_imp_aus.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/8_relative_imp_aus.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   relative importance of SMADI for Australia
#              using deterministic variance decomposition
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-08-25
##################################################################

library(terra)
library(lubridate)

# Paths
path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/weekly_logScaling/'
path2rsmci = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/weekly/'
path2rtci  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/weekly/'
path2vci   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/weekly/'
out_path   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/5_spatial_stats/relative_imp_aus_fast/'

if (!dir.exists(out_path)) dir.create(out_path, recursive=TRUE)

# Source the new deterministic importance function
source('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/functions/rel_imp_deterministic.R')

# Date range
DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by=7)

# File lists
smadi_fl    = paste0(path2smadi, format(DOI, '%Y%m%d_SMADI_SMAP+Himawari+MODIS_weekly_5km_logScaling.nc'))
rsmci_fl    = paste0(path2rsmci, format(DOI, '%Y%m%d_rSMCI_SMAP_weekly_5km.nc'))
rtci_fl     = paste0(path2rtci, format(DOI, '%Y%m%d_rTCI_Himawari_weekly_5km.nc'))
vci_lag_fl  = paste0(path2vci, format(DOI+14, '%Y%m%d_VCI_MODIS_weekly_5km.nc'))

# Create empty template raster for missing files
aus_5km = rast(ext(112, 154, -45, -10), res=0.05, crs='EPSG:4326')
aus_5km[] = NA

# Check and create missing files
for (k in 1:length(DOI)){
    if (!file.exists(smadi_fl[k])) writeRaster(aus_5km, filename=smadi_fl[k], overwrite=TRUE)
    if (!file.exists(rsmci_fl[k])) writeRaster(aus_5km, filename=rsmci_fl[k], overwrite=TRUE)
    if (!file.exists(rtci_fl[k]))  writeRaster(aus_5km, filename=rtci_fl[k], overwrite=TRUE)
    if (!file.exists(vci_lag_fl[k])) writeRaster(aus_5km, filename=vci_lag_fl[k], overwrite=TRUE)
}

# Load raster stacks
smadi_stk   = rast(smadi_fl)
rsmci_stk   = rast(rsmci_fl)
rtci_stk    = rast(rtci_fl)
vci_lag_stk = rast(vci_lag_fl)

#======================================================================
# TEST EXAMPLE: Extract and analyze single pixel
#======================================================================

# Test coordinate
test_coord = cbind(146.2907, -34.9893)  # lon, lat

print("Extracting time series at test location...")
smadi_test = extract(smadi_stk, test_coord)[,-1]  # remove ID column
rsmci_test = extract(rsmci_stk, test_coord)[,-1]
rtci_test  = extract(rtci_stk, test_coord)[,-1]
vci_test   = extract(vci_lag_stk, test_coord)[,-1]

# Combine into single vector
test_ts = c(as.numeric(smadi_test), 
            as.numeric(rsmci_test), 
            as.numeric(rtci_test), 
            as.numeric(vci_test))

# Calculate relative importance
print("Calculating relative importance...")
test_result = rel_imp_deterministic(test_ts)

print("Results for test location (-34.9893, 146.2907):")
print("\nTaylor-based decomposition:")
print(paste("  rSMCI importance:", round(test_result$taylor[1]*100, 1), "%"))
print(paste("  rTCI importance:",  round(test_result$taylor[2]*100, 1), "%"))
print(paste("  VCI importance:",   round(test_result$taylor[3]*100, 1), "%"))

print("\nSobol indices:")
print(paste("  rSMCI importance:", round(test_result$sobol[1]*100, 1), "%"))
print(paste("  rTCI importance:",  round(test_result$sobol[2]*100, 1), "%"))
print(paste("  VCI importance:",   round(test_result$sobol[3]*100, 1), "%"))

print("\nShapley values:")
print(paste("  rSMCI importance:", round(test_result$shapley[1]*100, 1), "%"))
print(paste("  rTCI importance:",  round(test_result$shapley[2]*100, 1), "%"))
print(paste("  VCI importance:",   round(test_result$shapley[3]*100, 1), "%"))

#======================================================================
# CONTINENTAL SCALE: Apply to all pixels (one method at a time)
#======================================================================

print("Processing continental scale...")

# Combine all raster stacks
combined_stk = c(smadi_stk, rsmci_stk, rtci_stk, vci_lag_stk)

# Processing functions for individual methods
process_taylor = function(combined_ts){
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

process_sobol = function(combined_ts){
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

process_shapley = function(combined_ts){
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

# Method 1: Taylor decomposition
print("Processing Method 1: Taylor-based decomposition...")
taylor_stk = app(combined_stk, fun = process_taylor)
names(taylor_stk) = c('rSMCI_importance', 'rTCI_importance', 'VCI_importance')

print("Saving Taylor metric results...")
writeCDF(taylor_stk, 
         filename = paste0(out_path, 'rel_imp_taylor_aus_weekly_5km.nc'),
         varname  = 'relative_importance_taylor',
         zname    = 'component',
         compression = 9,
         missval  = NA,
         overwrite = TRUE)

print("Taylor method complete!")

# Method 2: Sobol indices
print("Processing Method 2: Sobol indices...")
sobol_stk = app(combined_stk, fun = process_sobol)
names(sobol_stk) = c('rSMCI_importance', 'rTCI_importance', 'VCI_importance')

print("Saving Sobol metric results...")
writeCDF(sobol_stk, 
         filename = paste0(out_path, 'rel_imp_sobol_aus_weekly_5km.nc'),
         varname  = 'relative_importance_sobol',
         zname    = 'component',
         compression = 9,
         missval  = NA,
         overwrite = TRUE)

print("Sobol method complete!")

# Method 3: Shapley values
print("Processing Method 3: Shapley values...")
shapley_stk = app(combined_stk, fun = process_shapley)
names(shapley_stk) = c('rSMCI_importance', 'rTCI_importance', 'VCI_importance')

print("Saving Shapley metric results...")
writeCDF(shapley_stk, 
         filename = paste0(out_path, 'rel_imp_shapley_aus_weekly_5km.nc'),
         varname  = 'relative_importance_shapley',
         zname    = 'component',
         compression = 9,
         missval  = NA,
         overwrite = TRUE)

print("Shapley method complete!")

print("All processing complete! Three NetCDF files created:")
print(paste("  1.", paste0(out_path, 'rel_imp_taylor_aus_weekly_5km.nc')))
print(paste("  2.", paste0(out_path, 'rel_imp_sobol_aus_weekly_5km.nc')))
print(paste("  3.", paste0(out_path, 'rel_imp_shapley_aus_weekly_5km.nc')))
