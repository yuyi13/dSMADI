#!/usr/bin/env Rscript
# Script: 5_smadi_Yanco_monthly_comp.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 5_smadi_Yanco_monthly_comp.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/5_smadi_Yanco_monthly_comp.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   SMADI monthly maximum composite for Yanco
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-09-29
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

path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_Yanco_validation/smadi/daily/'
out_path   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_Yanco_validation/smadi/monthly/'

DOI = seq(as.Date('2016-01-01'), as.Date('2021-12-31'), by='month')

i = 12

    site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

    sitename = site_df$sitename[i]

    foreach (k = 1:length(DOI), .packages=c('terra')) %dopar% {

        print(paste0('Processing ', format(DOI[k], '%Y%m')))

        smadi_fl      = list.files(path2smadi, full.names=TRUE, pattern=(format(DOI[k], '%Y%m')))
        smadi_stk     = rast(smadi_fl)
        #smadi_stk[smadi_stk > 5] = NA

        smadi_monthly = app(smadi_stk, fun=quantile, probs=0.975, na.rm=TRUE)

        writeCDF(smadi_monthly, filename=paste0(out_path, format(DOI[k], '%Y%m%d'), '_SMADI_SMAP+MODIS+Himawari_monthly_100m.nc'), 
                 varname='SMADI', longname='Soil Moisture Agricultural Drought Index',
                 zname='time',
                 atts=c('source=SMAP L2, MCD43A4 NDVI, and Himawari 8/9 LST'),
                 compression=9, missval=NA, overwrite=TRUE)
    }
