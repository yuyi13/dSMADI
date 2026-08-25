#!/usr/bin/env Rscript
# Script: 1_ci_aus_monthly_comp.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 1_ci_aus_monthly_comp.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/1_ci_aus_monthly_comp.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   monthly median composite for each CI
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-08-18
# no runable code here, just for reference
##################################################################

library(terra)
library(foreach)
library(doParallel)

cl <- makeCluster(20)
print(cl)
registerDoParallel(cl)

path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily/'
out_smadi  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/monthly/'

path2smadi_log = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily_logScaling/'
out_smadi_log  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/monthly_logScaling/'

path2rsmci = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/daily_5km/'
out_rsmci  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rsmci/monthly/'

path2rtci  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/daily_5km/'
out_rtci   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/rtci/monthly/'

path2vci   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/daily_5km/'
out_vci_lag= '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_multi_ci_aus/vci/monthly/'

if (!dir.exists(out_smadi)) dir.create(out_smadi, recursive=TRUE)
if (!dir.exists(out_smadi_log)) dir.create(out_smadi_log, recursive=TRUE)
if (!dir.exists(out_rsmci)) dir.create(out_rsmci, recursive=TRUE)
if (!dir.exists(out_rtci)) dir.create(out_rtci, recursive=TRUE)
if (!dir.exists(out_vci_lag)) dir.create(out_vci_lag, recursive=TRUE)

DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by='month')

foreach (k = 1:length(DOI), .packages=c('terra')) %dopar% {

    aus_5km    = rast(ext(112, 154, -45, -10), res=0.05, crs='EPSG:4326')

    print(paste0('Processing ', format(DOI[k], '%Y%m')))

    # list smadi in the month
    smadi_fl      = list.files(path2smadi, full.names=TRUE, pattern=(format(DOI[k], '%Y%m')))
    smadi_stk     = rast(smadi_fl)

    # monthly median composite; 50 percentile
    smadi_monthly = app(smadi_stk, fun=quantile, probs=0.50, na.rm=TRUE)

    writeCDF(smadi_monthly, filename=paste0(out_smadi, format(DOI[k], '%Y%m%d'), '_SMADI_SMAP+Himawari+MODIS_monthly_5km.nc'), 
             varname='SMADI', longname='Soil Moisture Agricultural Drought Index',
             zname='time',
             compression=9, missval=NA, overwrite=TRUE)

    # list smadi log in the month
    smadi_log_fl  = list.files(path2smadi_log, full.names=TRUE, pattern=(format(DOI[k], '%Y%m')))
    smadi_log_stk = rast(smadi_log_fl)

    # monthly median composite; 50 percentile
    smadi_log_monthly = app(smadi_log_stk, fun=quantile, probs=0.50, na.rm=TRUE)

    writeCDF(smadi_log_monthly, filename=paste0(out_smadi_log, format(DOI[k], '%Y%m%d'), '_SMADI_SMAP+Himawari+MODIS_monthly_5km_logScaling.nc'), 
             varname='SMADI', longname='Soil Moisture Agricultural Drought Index (log-scaled)',
             zname='time',
             compression=9, missval=NA, overwrite=TRUE)

    # list rsmci in the month
    rsmci_fl      = list.files(path2rsmci, full.names=TRUE, pattern=(format(DOI[k], '%Y%m')))
    rsmci_stk     = rast(rsmci_fl)

    # monthly median composite; 50 percentile
    rsmci_monthly = app(rsmci_stk, fun=quantile, probs=0.50, na.rm=TRUE)

    writeCDF(rsmci_monthly, filename=paste0(out_rsmci, format(DOI[k], '%Y%m%d'), '_rSMCI_SMAP_monthly_5km.nc'), 
             varname = 'rSMCI',
             zname = 'time',
             compression = 9, missval = NA, overwrite = TRUE)

    # list rtci in the month
    rtci_fl      = list.files(path2rtci, full.names=TRUE, pattern=(format(DOI[k], '%Y%m')))
    rtci_stk     = rast(rtci_fl)

    # monthly median composite; 50 percentile
    rtci_monthly = app(rtci_stk, fun=quantile, probs=0.50, na.rm=TRUE)

    writeCDF(rtci_monthly, filename=paste0(out_rtci, format(DOI[k], '%Y%m%d'), '_rTCI_Himawari_monthly_5km.nc'), 
             varname = 'rTCI',
             zname = 'time',
             compression = 9, missval = NA, overwrite = TRUE)

    # list vci in the month, add 14-day lag
    vci_fl         = list.files(path2vci, pattern=(format(DOI[k], '%Y%m')))
    lagged_dates   = as.Date(substr(vci_fl, 1, 8), format='%Y%m%d') + 14 # calculate lagged dates
    vci_lag_fl     = paste0(path2vci, format(lagged_dates, '%Y%m%d'), '_VCI_MODIS_daily_5km.tif')

    vci_lag_stk    = rast(vci_lag_fl)

    # monthly median composite (with 14-day lag); 50 percentile
    vci_lag_monthly= app(vci_lag_stk, fun=quantile, probs=0.50, na.rm=TRUE)

    writeCDF(vci_lag_monthly, filename=paste0(out_vci_lag, format(DOI[k], '%Y%m%d'), '_VCI_lag_MODIS_monthly_5km.nc'), 
             varname = 'VCI_lag',
             zname = 'time',
             compression = 9, missval = NA, overwrite = TRUE)
}
