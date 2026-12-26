#!/usr/bin/env Rscript
# Script: 4_calc_smadi_local_logScaling.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 4_calc_smadi_local_logScaling.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/4_calc_smadi_local_logScaling.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   calculate SMADI with logarithmic scaling
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-07-25
# improvement: use logarithmic scaling on existing raw SMADI
##################################################################

source('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/functions/function_SetupForGraphics.R')
library(terra)
library(stringr)
library(foreach)
library(doParallel)

# parallel computing
cl = makeCluster(12)
registerDoParallel(cl)

site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

# Updated paths
raw_input_path = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_whisker/S-GRAFS/raw/ubestarfm/'
out_path = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/S-GRAFS/'

if (!dir.exists(out_path)) dir.create(out_path, recursive=TRUE)

# Function to apply logarithmic scaling
apply_log_scaling = function(raw_raster) {
    # Apply logarithmic scaling: log(x + 1, base = 40)
    scaled = log(raw_raster + 1, base = 40)
    
    # Handle any potential issues (though log should handle positive values well)
    scaled[is.infinite(scaled)] = NA
    scaled[is.nan(scaled)] = NA
    
    return(scaled)
}

foreach (i = 1:nrow(site_df), .packages=c('terra', 'ncdf4')) %dopar% {

    # get the site name
    site_df  = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')
    sitename = site_df$sitename[i]
    print(paste0('Processing site: ', sitename))

    DOI = seq(as.Date('2016-01-01'), as.Date('2024-01-14'), by='day')

    roi_100m = rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res=0.001, crs='EPSG:4326')
    roi_100m[] = NA

    # Define input and output directories
    raw_input = paste0(raw_input_path, sitename, '/')
    final_output = paste0(out_path, 'daily/ubestarfm/', sitename, '/')
    
    if (!dir.exists(final_output)) dir.create(final_output, recursive=TRUE)

    # Apply logarithmic scaling to existing raw SMADI files
    print(paste0('Applying logarithmic scaling for ', sitename))
    
    for (k in 1:length(DOI)){
        raw_smadi_file = paste0(raw_input, 'SMADI_raw_ubESTARFM_100m_', format(DOI[k], '%Y%m%d'), '.tif')
        final_smadi_file = paste0(final_output, 'SMADI_ubESTARFM_100m_', format(DOI[k], '%Y%m%d'), '.tif')
        
        if (file.exists(raw_smadi_file)) {
            raw_smadi = rast(raw_smadi_file)
            
            # Apply logarithmic scaling
            scaled_smadi = apply_log_scaling(raw_smadi)
            names(scaled_smadi) = 'SMADI'
            
            writeRaster(scaled_smadi, final_smadi_file, overwrite=TRUE)
        } else {
            # Create NA raster for missing data
            writeRaster(roi_100m, final_smadi_file, overwrite=TRUE)
        }
    }
    
    print(paste0('Completed logarithmic scaling for ', sitename))
}
