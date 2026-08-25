#!/usr/bin/env Rscript
# Script: 5_calc_smadi_Yanco.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 5_calc_smadi_Yanco.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/5_calc_smadi_Yanco.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   calculate SMADI for Yanco using upscaled SM data
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-11-17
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

path2cond_sm   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/local/Yanco/sm_upscaled/'
path2upscale   = '/datasets/work/d61-af-soilmoisture/work/model_averaging/4_upscaled_sm/100m/global/rf/'
path2ci        = '/scratch3/yu071/agri_drought/4_multi_ci_local/'

out_path       = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_Yanco_validation/smadi_upscaled/daily/'

i = 12

    sitename = site_df$sitename[i]
    print(paste0('Processing site: ', sitename))

    DOI = seq(as.Date('2016-01-01'), as.Date('2022-01-14'), by='day')

    # calc smadi
    foreach (k = 1:length(DOI), .packages=c('terra')) %dopar% {

        roi_100m = rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res=0.001, crs='+proj=longlat +datum=WGS84')
        roi_100m[] = NA

        month_str = format(DOI[k], '%m')

        # monthly condition index
        sm_max    = rast(paste0(path2cond_sm, 'sm_2016-2021_', month_str, '_max_0.975.tif'))
        sm_min    = rast(paste0(path2cond_sm, 'sm_2016-2021_', month_str, '_min_0.025.tif'))

        rtci_file  = paste0(path2ci, sitename, '/rtci/rTCI_ubESTARFM_100m_', format(DOI[k], '%Y%m%d.tif'))
        # vegetation response has a 14-day lag
        vci_file  = paste0(path2ci, sitename, '/vci_ub/VCI_ubESTARFM_100m_', format(DOI[k+14], '%Y%m%d.tif')) # use unbiased vci
        sm_file   = paste0(path2upscale, format(DOI[k], 'Upscaled_SM_rf_daily_100m_%Y%m%d.tif'))

        if (file.exists(rtci_file) & file.exists(vci_file) & file.exists(sm_file)){

            rtci  = rast(rtci_file)
            vci   = rast(vci_file)

            sm    = rast(sm_file)
            rsmci = (sm_max - sm) / (sm_max - sm_min)
            rsmci[rsmci > 1] = 1; rsmci[rsmci < 0] = 0

            smadi = rsmci * rtci / vci; names(smadi) = 'SMADI'
            smadi[smadi > 5] = 5; smadi[smadi < 0] = 0
    
            writeRaster(smadi, paste0(out_path, 'SMADI_upscaled_100m_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)

        } else {

            print(paste0('Some files not found: ', sm_file))
            writeRaster(roi_100m, paste0(out_path, 'SMADI_upscaled_100m_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)
        }
    }
