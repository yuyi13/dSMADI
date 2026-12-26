#!/usr/bin/env Rscript
# Script: 1_project_ci.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 1_project_ci.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/1_project_ci.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   resample different CI to 5km
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-08-17
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(foreach)
library(doParallel)

# parallel computing
cl = makeCluster(20)
registerDoParallel(cl)

path2rsmci   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/daily/'
path2rtci    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/daily/'
path2vci     = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/daily/'

out_path_rsmci = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/daily_5km/'
out_path_rtci  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/daily_5km/'
out_path_vci   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/daily_5km/'

if (!dir.exists(out_path_rsmci)) dir.create(out_path_rsmci, recursive=TRUE)
if (!dir.exists(out_path_rtci)) dir.create(out_path_rtci, recursive=TRUE)
if (!dir.exists(out_path_vci)) dir.create(out_path_vci, recursive=TRUE)

DOI = seq(as.Date('2022-01-01'), as.Date('2024-01-14'), by='day')

foreach (k = 1:length(DOI), .packages=c('terra', 'stringr', 'ncdf4')) %dopar% {
#for (k in 1:length(DOI)) {

    aus_5km   = rast(ext(112, 154, -45, -10), res=0.05, crs='EPSG:4326')
    aus_5km[] = NA

    rsmci_file = paste0(path2rsmci, format(DOI[k], '%Y%m%d_rSMCI_SMAP_daily_10km.tif'))
    rtci_file  = paste0(path2rtci, format(DOI[k], '%Y%m%d_rTCI_Himawari_daily_2km.tif'))
    vci_file   = paste0(path2vci, format(DOI[k], '%Y%m%d_VCI_MODIS_daily_500m.tif'))

    print(paste0('Processing: ', DOI[k]))

    if (file.exists(rsmci_file)) {
        rsmci     = rast(rsmci_file)
        rsmci_5km = project(rsmci, aus_5km, method='near')
    } else {
        rsmci_5km = aus_5km
    }
    
    if (file.exists(rtci_file)) {
        rtci     = rast(rtci_file)
        rtci_5km = project(rtci, aus_5km, method='near')
    } else {
        rtci_5km = aus_5km
    }

    if (file.exists(vci_file)) {
        vci     = rast(vci_file)
        vci_5km = project(vci, aus_5km, method='near')
    } else {
        vci_5km = aus_5km
    }

    writeRaster(rsmci_5km, filename = paste0(out_path_rsmci, format(DOI[k], '%Y%m%d_rSMCI_SMAP_daily_5km.tif')), overwrite=TRUE)
    writeRaster(rtci_5km, filename = paste0(out_path_rtci, format(DOI[k], '%Y%m%d_rTCI_Himawari_daily_5km.tif')), overwrite=TRUE)
    writeRaster(vci_5km, filename = paste0(out_path_vci, format(DOI[k], '%Y%m%d_VCI_MODIS_daily_5km.tif')), overwrite=TRUE)
}
