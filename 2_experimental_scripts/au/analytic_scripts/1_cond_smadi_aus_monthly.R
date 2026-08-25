#!/usr/bin/env Rscript
# Script: 1_cond_smadi_aus_monthly.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 1_cond_smadi_aus_monthly.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/1_cond_smadi_aus_monthly.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   cond index for Australia using local 10 am smadi data
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-08-07
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)
library(stringr)
library(lubridate)
library(foreach)
library(doParallel)

cl = makeCluster(3)
registerDoParallel(cl)

path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_daily_10am_local_5km/no_climatology/'
out_path   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/smadi/aus/'

aus_temp = rast(ext(112, 154, -45, -10), res=0.02, crs=PROJ_LATLON)

# we want to remove the climatology effects, so we need to calculate the max and min for each month

foreach (m = 1:12, .packages=c('terra', 'stringr')) %dopar% {

    DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by='day')
 
    smadi_fl   = list.files(path2smadi, pattern='.nc$', full.names=TRUE)

    # get only January data during 2016-2023
    month_idx  = which(format(DOI, '%m') == str_pad(m, 2, pad='0', side='left'))
    chosen_DOI = DOI[month_idx]

    # get files that are in the DOI
    smadi_select_idx = as.Date(str_sub(smadi_fl, -47, -40), '%Y%m%d') %in% chosen_DOI
    chosen_smadi_fl    = smadi_fl[smadi_select_idx]

    ###################
    # smadi max and min
    ###################

    print(paste0('processing smadi max and min for month: ', str_pad(m, 2, pad='0', side='left')))

    smadi_stk   = rast(chosen_smadi_fl)
    smadi_quant = quantile(smadi_stk, probs=c(0.025,0.975), na.rm=TRUE)

    smadi_min   = smadi_quant[[1]]
    smadi_max   = smadi_quant[[2]]

    writeRaster(smadi_min, paste0(out_path, 'smadi_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_min_0.025.tif'), overwrite=TRUE)
    writeRaster(smadi_max, paste0(out_path, 'smadi_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_max_0.975.tif'), overwrite=TRUE)
    
    rm(smadi_stk)

}
