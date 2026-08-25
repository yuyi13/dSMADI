#!/usr/bin/env Rscript
# Script: 8_relative_imp_local.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 8_relative_imp_local.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/8_relative_imp_local.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   local relative importance of SMADI
#              using deterministic variance decomposition
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-08-25
##################################################################

library(terra)
library(lubridate)
library(stringr)
library(foreach)
library(doParallel)

# Source the new deterministic importance function
source('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/functions/rel_imp_deterministic.R')

# Parallel computing
cl = makeCluster(12)
registerDoParallel(cl)

# Read study sites
site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

# Date range
DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by=7)

# Paths
path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/S-GRAFS/weekly/ubestarfm/'
path2ci    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_multi_ci_local/'
out_path   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/5_spatial_stats/relative_imp_local_fast/grafs_weekly/'

if (!dir.exists(out_path)) dir.create(out_path, recursive=TRUE)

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

# Process each site in parallel
foreach (i = 1:nrow(site_df), 
        .packages = c('terra', 'ncdf4', 'stringr'),
        .export = c('process_taylor', 'process_sobol', 'process_shapley')) %dopar% {
    
    # Source the function within parallel worker
    source('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/functions/rel_imp_deterministic.R')
    
    sitename = site_df$sitename[i]
    print(paste0('Processing site: ', sitename))
    
    # Site-specific paths
    path2smadi_site = paste0(path2smadi, sitename)
    path2rsmci      = paste0(path2ci, sitename, '/rsmci_grafs/weekly')
    path2rtci       = paste0(path2ci, sitename, '/rtci/weekly')
    path2vci        = paste0(path2ci, sitename, '/vci_ub/weekly')
    
    # File lists
    smadi_fl = list.files(path2smadi_site, full.names=TRUE)
    rsmci_fl = list.files(path2rsmci, full.names=TRUE)
    rtci_fl  = list.files(path2rtci, full.names=TRUE)
    vci_fl   = list.files(path2vci, full.names=TRUE)
    
    # Read the rasters and assign time
    smadi_stk = rast(smadi_fl);   time(smadi_stk) = as.Date(str_sub(basename(smadi_fl), -11, -4), '%Y%m%d')
    rsmci_stk = rast(rsmci_fl);   time(rsmci_stk) = as.Date(str_sub(basename(rsmci_fl), -11, -4), '%Y%m%d')
    rtci_stk  = rast(rtci_fl);    time(rtci_stk)  = as.Date(str_sub(basename(rtci_fl), -11, -4), '%Y%m%d')
    vci_stk   = rast(vci_fl);     time(vci_stk)   = as.Date(str_sub(basename(vci_fl), -11, -4), '%Y%m%d')
    
    # Match the time
    smadi_stk = smadi_stk[[which(time(smadi_stk) %in% time(rtci_stk))]]
    rsmci_stk = rsmci_stk[[which(time(rsmci_stk) %in% time(rtci_stk))]]
    vci_stk   = vci_stk[[which(time(vci_stk) %in% time(rtci_stk))]]
    
    # Consider the 2-week lag for VCI
    smadi_stk   = smadi_stk[[1:(nlyr(smadi_stk)-2)]]
    rsmci_stk   = rsmci_stk[[1:(nlyr(rsmci_stk)-2)]]
    rtci_stk    = rtci_stk[[1:(nlyr(rtci_stk)-2)]]
    vci_lag_stk = vci_stk[[3:(nlyr(vci_stk))]]
    
    # Combine all the raster stacks
    combined_stk = c(smadi_stk, rsmci_stk, rtci_stk, vci_lag_stk)

    #======================================================================
    # TEST: Extract and analyze single pixel at site location
    #======================================================================
    
    # Get site coordinates
    site_lon = site_df$lon[i]
    site_lat = site_df$lat[i]
    site_coord = cbind(site_lon, site_lat)
    
    print(paste0('  Testing single pixel extraction at site ', sitename, ' (', site_lat, ', ', site_lon, ')...'))
    
    # Extract time series at site location
    site_ts = extract(combined_stk, site_coord)[,-1]  # remove ID column
    site_ts_vec = as.numeric(site_ts)
    
    # Test each method individually
    taylor_results  = process_taylor(site_ts_vec)
    sobol_results   = process_sobol(site_ts_vec)
    shapley_results = process_shapley(site_ts_vec)
    
    # Create results data frame for this site
    site_test_df = data.frame(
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
    
    # Save individual site test results
    write.csv(site_test_df, 
              file = paste0(out_path, sitename, '_test_results.csv'),
              row.names = FALSE)

    #======================================================================
    # SPATIAL ANALYSIS: Apply to all pixels (one method at a time)
    #======================================================================
    
    # Method 1: Taylor decomposition
    print(paste0('  Processing Method 1: Taylor decomposition for ', sitename, '...'))
    taylor_stk = app(combined_stk, fun = process_taylor)
    names(taylor_stk) = c('rSMCI_importance', 'rTCI_importance', 'VCI_importance')
    
    print(paste0('  Saving Taylor metric results for ', sitename, '...'))
    writeCDF(taylor_stk, 
             filename = paste0(out_path, sitename, '_rel_imp_taylor_100m.nc'),
             varname  = 'relative_importance_taylor',
             zname    = 'component',
             compression = 9,
             missval  = NA,
             overwrite = TRUE)
    
    print(paste0('  Taylor method complete for ', sitename))
    
    # Method 2: Sobol indices
    print(paste0('  Processing Method 2: Sobol indices for ', sitename, '...'))
    sobol_stk = app(combined_stk, fun = process_sobol)
    names(sobol_stk) = c('rSMCI_importance', 'rTCI_importance', 'VCI_importance')
    
    print(paste0('  Saving Sobol metric results for ', sitename, '...'))
    writeCDF(sobol_stk, 
             filename = paste0(out_path, sitename, '_rel_imp_sobol_100m.nc'),
             varname  = 'relative_importance_sobol',
             zname    = 'component',
             compression = 9,
             missval  = NA,
             overwrite = TRUE)
    
    print(paste0('  Sobol method complete for ', sitename))
    
    # Method 3: Shapley values
    print(paste0('  Processing Method 3: Shapley values for ', sitename, '...'))
    shapley_stk = app(combined_stk, fun = process_shapley)
    names(shapley_stk) = c('rSMCI_importance', 'rTCI_importance', 'VCI_importance')
    
    print(paste0('  Saving Shapley metric results for ', sitename, '...'))
    writeCDF(shapley_stk, 
             filename = paste0(out_path, sitename, '_rel_imp_shapley_100m.nc'),
             varname  = 'relative_importance_shapley',
             zname    = 'component',
             compression = 9,
             missval  = NA,
             overwrite = TRUE)
    
    print(paste0('  Shapley method complete for ', sitename))
    print(paste0('  All processing completed for ', sitename))
}

# Stop cluster
stopCluster(cl)

#======================================================================
# COLLATE TEST RESULTS
#======================================================================

print("Collating test results from all sites...")

# Read all individual test result files
test_files = list.files(out_path, pattern = "_test_results.csv$", full.names = TRUE)

if (length(test_files) > 0) {
    # Read and combine all test results
    all_test_results = do.call(rbind, lapply(test_files, read.csv))
    
    # Save collated results
    collated_file = paste0(out_path, 'all_sites_test_results_collated.csv')
    write.csv(all_test_results, file = collated_file, row.names = FALSE)
    
    print(paste0("Test results collated and saved to: ", collated_file))
    
    # Print summary statistics
    print("\nSummary of test results across all sites:")
    print("Taylor-based decomposition means:")
    print(paste("  rSMCI:", round(mean(all_test_results$taylor_rSMCI, na.rm=TRUE)*100, 1), "%"))
    print(paste("  rTCI:",  round(mean(all_test_results$taylor_rTCI, na.rm=TRUE)*100, 1), "%"))
    print(paste("  VCI:",   round(mean(all_test_results$taylor_VCI, na.rm=TRUE)*100, 1), "%"))
    
    print("Sobol indices means:")
    print(paste("  rSMCI:", round(mean(all_test_results$sobol_rSMCI, na.rm=TRUE)*100, 1), "%"))
    print(paste("  rTCI:",  round(mean(all_test_results$sobol_rTCI, na.rm=TRUE)*100, 1), "%"))
    print(paste("  VCI:",   round(mean(all_test_results$sobol_VCI, na.rm=TRUE)*100, 1), "%"))
    
    print("Shapley values means:")
    print(paste("  rSMCI:", round(mean(all_test_results$shapley_rSMCI, na.rm=TRUE)*100, 1), "%"))
    print(paste("  rTCI:",  round(mean(all_test_results$shapley_rTCI, na.rm=TRUE)*100, 1), "%"))
    print(paste("  VCI:",   round(mean(all_test_results$shapley_VCI, na.rm=TRUE)*100, 1), "%"))
}

print("\nAll sites processed successfully!")
print(paste("Output files saved to:", out_path))
