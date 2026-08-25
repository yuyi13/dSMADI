#!/usr/bin/env Rscript
# Script: 1_ci_aus_weekly_comp.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 1_ci_aus_weekly_comp.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/1_ci_aus_weekly_comp.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   weekly median composite for each CI
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-08-18
# no runable code here, just for reference
##################################################################

library(terra)
library(foreach)
library(doParallel)

cl <- makeCluster(20)
print(cl)
registerDoParallel(cl)

path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily/'
out_smadi  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/weekly/'
if (!dir.exists(out_smadi)) dir.create(out_smadi, recursive=TRUE)

path2smadi_log = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily_logScaling/'
out_smadi_log  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/weekly_logScaling/'
if (!dir.exists(out_smadi_log)) dir.create(out_smadi_log, recursive=TRUE)

path2rsmci = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/daily_5km/'
out_rsmci  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/weekly/'
if (!dir.exists(out_rsmci)) dir.create(out_rsmci, recursive=TRUE)

path2rtci  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/daily_5km/'
out_rtci   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/weekly/'
if (!dir.exists(out_rtci)) dir.create(out_rtci, recursive=TRUE)

path2vci   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/daily_5km/'
out_vci    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/weekly/'
if (!dir.exists(out_vci)) dir.create(out_vci, recursive=TRUE)

DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by=7)

foreach (k = 1:length(DOI), .packages=c('terra')) %dopar% {

    print(paste0('Processing ', format(DOI[k], '%Y%m%d')))

    week_dates = format(seq(DOI[k], DOI[k]+6, by='day'), '%Y%m%d')

    # list smadi in the week
    smadi_fl      = list.files(path2smadi, full.names=TRUE, pattern = paste(week_dates, collapse='|'))
    smadi_stk     = rast(smadi_fl)

    # weekly median composite; 50 percentile
    smadi_weekly  = app(smadi_stk, fun=quantile, probs=0.50, na.rm=TRUE)

    writeCDF(smadi_weekly, filename=paste0(out_smadi, format(DOI[k], '%Y%m%d'), '_SMADI_SMAP+Himawari+MODIS_weekly_5km.nc'), 
             varname='SMADI',
             zname='time',
             compression=9, missval=NA, overwrite=TRUE)

    # list smadi log in the week
    smadi_log_fl  = list.files(path2smadi_log, full.names=TRUE, pattern = paste(week_dates, collapse='|'))
    smadi_log_stk = rast(smadi_log_fl)

    # weekly median composite; 50 percentile
    smadi_log_weekly = app(smadi_log_stk, fun=quantile, probs=0.50, na.rm=TRUE)

    writeCDF(smadi_log_weekly, filename=paste0(out_smadi_log, format(DOI[k], '%Y%m%d'), '_SMADI_SMAP+Himawari+MODIS_weekly_5km_logScaling.nc'), 
             varname='SMADI',
             zname='time',
             compression=9, missval=NA, overwrite=TRUE)

    # list rsmci in the week
    rsmci_fl     = list.files(path2rsmci, full.names=TRUE, pattern = paste(week_dates, collapse='|'))
    rsmci_stk    = rast(rsmci_fl)

    # weekly median composite; 50 percentile
    rsmci_weekly = app(rsmci_stk, fun=quantile, probs=0.50, na.rm=TRUE)

    writeCDF(rsmci_weekly, filename=paste0(out_rsmci, format(DOI[k], '%Y%m%d'), '_rSMCI_SMAP_weekly_5km.nc'), 
             varname = 'rSMCI',
             zname = 'time',
             compression = 9, missval = NA, overwrite = TRUE)

    # list rtci in the week
    rtci_fl     = list.files(path2rtci, full.names=TRUE, pattern = paste(week_dates, collapse='|'))
    rtci_stk    = rast(rtci_fl)

    # weekly median composite; 50 percentile
    rtci_weekly = app(rtci_stk, fun=quantile, probs=0.50, na.rm=TRUE)

    writeCDF(rtci_weekly, filename=paste0(out_rtci, format(DOI[k], '%Y%m%d'), '_rTCI_Himawari_weekly_5km.nc'), 
             varname = 'rTCI',
             zname = 'time',
             compression = 9, missval = NA, overwrite = TRUE)

    # list vci in the week
    vci_fl     = list.files(path2vci, full.names=TRUE, pattern = paste(week_dates, collapse='|'))
    vci_stk    = rast(vci_fl)

    # weekly median composite; 50 percentile
    vci_weekly = app(vci_stk, fun=quantile, probs=0.50, na.rm=TRUE)
    aus_shp    = vect('/datasets/work/d61-af-soilmoisture/work/AUS_boundaries/AUS_adm/AUS_adm0.shp')
    vci_weekly = mask(vci_weekly, aus_shp)

    writeCDF(vci_weekly, filename=paste0(out_vci, format(DOI[k], '%Y%m%d'), '_VCI_MODIS_weekly_5km.nc'), 
             varname = 'VCI',
             zname = 'time',
             compression = 9, missval = NA, overwrite = TRUE)
}
