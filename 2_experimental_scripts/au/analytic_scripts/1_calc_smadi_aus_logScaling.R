#!/usr/bin/env Rscript
# Script: 1_calc_smadi_aus_logScaling.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 1_calc_smadi_aus_logScaling.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/1_calc_smadi_aus_logScaling.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   calculate SMADI time series for Australia
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-08-17
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(stringr)
library(foreach)
library(doParallel)

cl <- makeCluster(20)
print(cl)
registerDoParallel(cl)

path2ci        = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/'
out_path_daily = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily/'
out_path_log   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily_logScaling/'

if (!dir.exists(out_path_daily)) dir.create(out_path_daily, recursive=TRUE)
if (!dir.exists(out_path_log)) dir.create(out_path_log, recursive=TRUE)

DOI = seq(as.Date('2023-12-18'), as.Date('2024-01-14'), by='day')

foreach (k = 1:length(DOI), .packages=c('terra')) %dopar% {

    print(paste0('Processing date: ', format(DOI[k], '%Y-%m-%d')))

    # 5 km template
    aus_5km   = rast(ext(112, 154, -45, -10), res=0.05, crs='EPSG:4326')
    aus_5km[] = NA

    # reservsed smci
    rsmci_file = paste0(path2ci, 'rsmci/daily_5km/', format(DOI[k], '%Y%m%d'), '_rSMCI_SMAP_daily_5km.tif')
    if (file.exists(rsmci_file)) {
        rsmci = rast(rsmci_file)
    } else {
        rsmci = aus_5km
    }

    # reservsed tci
    rtci_file = paste0(path2ci, 'rtci/daily_5km/', format(DOI[k], '%Y%m%d'), '_rTCI_Himawari_daily_5km.tif')
    if (file.exists(rtci_file)) {
        rtci = rast(rtci_file)
    } else {
        rtci = aus_5km
    }

    # vegetation has a lag of 14 days
    vci_file = paste0(path2ci, 'vci/daily_5km/', format(DOI[k+14], '%Y%m%d'), '_VCI_MODIS_daily_5km.tif')
    if (file.exists(vci_file)) {
        vci_lag = rast(vci_file)
    } else {
        vci_lag = aus_5km
    }

    smadi = rsmci * rtci / vci_lag
    smadi_log = log(smadi + 1, base = 40)
    
    writeCDF(smadi, filename=paste0(out_path_daily, format(DOI[k], '%Y%m%d'), '_SMADI_SMAP+Himawari+MODIS_daily_5km.nc'), 
             varname='SMADI', longname='Soil Moisture Agricultural Drought Index',
             zname='time',
             atts=c('source=SMAP L2, Himawari 8/9 LST and MCD43A4 NDVI'),
             compression=9, missval=NA, overwrite=TRUE)

    writeCDF(smadi_log, filename=paste0(out_path_log, format(DOI[k], '%Y%m%d'), '_SMADI_SMAP+Himawari+MODIS_daily_5km_logScaling.nc'), 
             varname='SMADI', longname='Soil Moisture Agricultural Drought Index',
             zname='time',
             atts=c('source=SMAP L2, Himawari 8/9 LST and MCD43A4 NDVI, scaled using a logarithmic function with base 40'),
             compression=9, missval=NA, overwrite=TRUE)
}
