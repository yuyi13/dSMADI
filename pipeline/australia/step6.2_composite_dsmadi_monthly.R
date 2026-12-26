#!/usr/bin/env Rscript
# Script: 4_smadi_local_monthly_comp.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 4_smadi_local_monthly_comp.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/4_smadi_local_monthly_comp.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   SMADI monthly median composite at local scale
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-08-18
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(stringr)
library(foreach)
library(doParallel)

# parallel computing
cl = makeCluster(12)
registerDoParallel(cl)

site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

#path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_daily_100m/'
#out_path   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_monthly_100m/'
path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/S-GRAFS/daily/ubestarfm/'
out_path   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/S-GRAFS/monthly/ubestarfm/'

DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by='month')

foreach (i = 1:nrow(site_df), .packages=c('terra', 'ncdf4')) %dopar% {

    site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

    sitename = site_df$sitename[i]
    output   = paste0(out_path, sitename, '/')
    if (!dir.exists(output)) dir.create(output, recursive=TRUE)

    for (k in 1:length(DOI)){

        print(paste0('Processing ', format(DOI[k], '%Y%m')))

        smadi_fl      = list.files(paste0(path2smadi, sitename), full.names=TRUE, pattern=(format(DOI[k], '%Y%m')))
        smadi_stk     = rast(smadi_fl)
        #smadi_stk[smadi_stk > 5] = NA

        smadi_monthly = app(smadi_stk, fun=quantile, probs=0.50, na.rm=TRUE)

        writeCDF(smadi_monthly, filename=paste0(output, format(DOI[k], 'SMADI_ubESTARFM_monthly_100m_%Y%m.nc')),
                 varname='SMADI', longname='Soil Moisture Agricultural Drought Index',
                 zname='time',
                 compression=9, missval=NA, overwrite=TRUE)
    }
}
