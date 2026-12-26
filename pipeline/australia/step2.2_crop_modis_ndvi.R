#!/usr/bin/env Rscript
# Script: 1_crop_nbar_ndvi.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 1_crop_nbar_ndvi.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/1_crop_nbar_ndvi.R
# Dependencies: R packages and external tools documented in the script body.

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(stringr)
library(terra)
library(foreach)
library(doParallel)

site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

# parallel computing
cl = makeCluster(12)
registerDoParallel(cl)

DOI = seq(as.Date('2015-08-01'), as.Date('2024-03-31'), by='day')

path2ndvi_mdis = '/datasets/work/d61-af-soilmoisture/work/MODIS_data/MCD43A4_BRDF/NDVI/'
path2ndvi_lsat = '/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_ndvi_masked/'
out_path       = '/datasets/work/d61-af-soilmoisture/work/agri_drought/2_modis_ndvi_nbar/'

foreach (i = 1:nrow(site_df), .packages=c('terra', 'stringr', 'ncdf4')) %dopar% {

    # study roi
    PROJ_LATLON = '+proj=longlat +datum=WGS84'
    roi = rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res=0.001, crs=PROJ_LATLON)

    # output
    output = paste0(out_path, site_df$sitename[i], '/')
    if (!dir.exists(output)) dir.create(output, recursive = TRUE)

    for (k in 1:length(DOI)) {
        
        # find the MODIS NBAR data
        ndvi_file = paste0(path2ndvi_mdis, format(DOI[k], '%Y%m%d_MCD43A4_NDVI_AusSubset.tif'))
        
        if (file.exists(ndvi_file)) {

            # crop to the study site
            ndvi_rst = rast(ndvi_file)
            ndvi_roi = project(ndvi_rst, roi, method='near')
            writeRaster(ndvi_roi, paste0(output, 'MCD43A4_NDVI_NBAR_', format(DOI[k], '%Y%m%d.tif')), overwrite=TRUE)

        } else {
            
            writeRaster(roi, paste0(output, 'MCD43A4_NDVI_NBAR_', format(DOI[k], '%Y%m%d.tif')), overwrite=TRUE)
        }
    }
}
