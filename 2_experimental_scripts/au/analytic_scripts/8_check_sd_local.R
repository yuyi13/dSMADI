#!/usr/bin/env Rscript
# Script: 8_check_sd_local.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 8_check_sd_local.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/8_check_sd_local.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   check standard dev for local sites
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-11-25
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(lubridate)
library(relaimpo)
library(terra)
library(stringr)
library(foreach)
library(doParallel)

# parallel computing
cl = makeCluster(12)
registerDoParallel(cl)

site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by='month')

path2smadi = '/scratch3/yu071/agri_drought/4_smadi_local_monthly_100m/ubestarfm/'
path2ci    = '/scratch3/yu071/agri_drought/4_multi_ci_local/'
out_path   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/5_spatial_stats/sd_local/'

foreach (i = 1:nrow(site_df), .packages=c('terra', 'ncdf4', 'stringr', 'relaimpo')) %dopar% {

    source('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/functions/rel_imp_pixelwise.R')

    sitename        = site_df$sitename[i]

    path2smadi_site = paste0(path2smadi, sitename)
    path2rsmci      = paste0(path2ci, sitename, '/rsmci/monthly')
    path2rtci       = paste0(path2ci, sitename, '/rtci/monthly')
    path2vci_lag    = paste0(path2ci, sitename, '/vci_ub/monthly')

    smadi_fl    = list.files(path2smadi_site, full.names=TRUE)
    rsmci_fl    = list.files(path2rsmci, full.names=TRUE)
    rtci_fl     = list.files(path2rtci, full.names=TRUE)
    vci_lag_fl  = list.files(path2vci_lag, full.names=TRUE)

    smadi_stk   = rast(smadi_fl)
    rsmci_stk   = rast(rsmci_fl)
    rtci_stk    = rast(rtci_fl)
    vci_lag_stk = rast(vci_lag_fl)

    smadi_sd    = app(smadi_stk, fun=sd, na.rm=TRUE)
    rsmci_sd    = app(rsmci_stk, fun=sd, na.rm=TRUE)
    rtci_sd     = app(rtci_stk, fun=sd, na.rm=TRUE)
    vci_lag_sd  = app(vci_lag_stk, fun=sd, na.rm=TRUE)

    combined_sd = c(smadi_sd, rsmci_sd, rtci_sd, vci_lag_sd)

    writeCDF(combined_sd, filename=paste0(out_path, sitename, '_sd_local_100m.nc'), 
             varname = 'sd',
             zname = 'different variables',
             compression = 9,
             missval = NA, 
             overwrite = TRUE)
}
