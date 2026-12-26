#!/usr/bin/env Rscript
# Script: 4_cond_cap_local_monthly.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 4_cond_cap_local_monthly.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/4_cond_cap_local_monthly.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   calculate the local conditional index for SMADI
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-09-27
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

path2lst_100m     = '/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_lst/'
path2ndvi_100m    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi/'
path2ndvi_100m_ub = '/scratch3/yu071/agri_drought/3_ubestarfm_ndvi/'
path2smap         = '/datasets/work/d61-af-soilmoisture/work/model_averaging/SMAP/SMAP_L2_SM_vol/'
path2upscale      = '/datasets/work/d61-af-soilmoisture/work/model_averaging/4_upscaled_sm/100m/global/rf/'

out_path          = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/local/'

foreach (i = 1:nrow(site_df), .packages=c('terra', 'stringr')) %dopar% {

    site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

    DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by='day')

    # get the site name
    sitename = site_df$sitename[i]
    print(paste0('Processing site: ', sitename))

    # site roi
    roi_100m = rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res=0.001, crs='+proj=longlat +datum=WGS84')

    # get the file names
    lst_fl     = list.files(paste0(path2lst_100m, sitename), full.names=TRUE, pattern='.tif$')
    ndvi_fl    = list.files(paste0(path2ndvi_100m, sitename), full.names=TRUE, pattern='.tif$')
    ndvi_ub_fl = list.files(paste0(path2ndvi_100m_ub, sitename), full.names=TRUE, pattern='.tif$')

    for (m in 1:12){

        # get monthly data during 2016-2023
        month_idx  = which(format(DOI, '%m') == str_pad(m, 2, pad='0', side='left'))
        chosen_DOI = DOI[month_idx]

        # get files that are in the DOI
        lst_select_idx  = as.Date(str_sub(lst_fl, -17, -10), '%Y%m%d') %in% chosen_DOI
        chosen_lst_fl   = lst_fl[lst_select_idx]

        ndvi_select_idx = as.Date(str_sub(ndvi_fl, -12, -5), '%Y%m%d') %in% chosen_DOI
        chosen_ndvi_fl  = ndvi_fl[ndvi_select_idx]

        ndvi_ub_select_idx = as.Date(str_sub(ndvi_ub_fl, -12, -5), '%Y%m%d') %in% chosen_DOI
        chosen_ndvi_ub_fl  = ndvi_ub_fl[ndvi_ub_select_idx]

        # output path
        lst_output  = paste0(out_path, sitename, '/lst/'); if (!dir.exists(lst_output)) dir.create(lst_output, recursive=TRUE)
        ndvi_output = paste0(out_path, sitename, '/ndvi/'); if (!dir.exists(ndvi_output)) dir.create(ndvi_output, recursive=TRUE)
        ndvi_ub_output = paste0(out_path, sitename, '/ndvi_ub/'); if (!dir.exists(ndvi_ub_output)) dir.create(ndvi_ub_output, recursive=TRUE)

        # lst max and min
        lst_stk   = rast(chosen_lst_fl)
        lst_quant = quantile(lst_stk, probs=c(0.025,0.975), na.rm=TRUE)

        lst_min   = lst_quant[[1]]; writeRaster(lst_min, paste0(lst_output, 'lst_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_min_0.025.tif'), overwrite=TRUE)
        lst_max   = lst_quant[[2]]; writeRaster(lst_max, paste0(lst_output, 'lst_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_max_0.975.tif'), overwrite=TRUE)

        rm(lst_stk)

        # ndvi max and min
        ndvi_stk  = rast(chosen_ndvi_fl)
        ndvi_quant= quantile(ndvi_stk, probs=c(0.025,0.975), na.rm=TRUE)

        ndvi_min  = ndvi_quant[[1]]; writeRaster(ndvi_min, paste0(ndvi_output, 'ndvi_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_min_0.025.tif'), overwrite=TRUE)
        ndvi_max  = ndvi_quant[[2]]; writeRaster(ndvi_max, paste0(ndvi_output, 'ndvi_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_max_0.975.tif'), overwrite=TRUE)
    
        rm(ndvi_stk)

        # unbiased ndvi max and min
        ndvi_ub_stk  = rast(chosen_ndvi_ub_fl)
        ndvi_ub_quant= quantile(ndvi_ub_stk, probs=c(0.025,0.975), na.rm=TRUE)

        ndvi_ub_min  = ndvi_ub_quant[[1]]; writeRaster(ndvi_ub_min, paste0(ndvi_ub_output, 'ndvi_ub_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_min_0.025.tif'), overwrite=TRUE)
        ndvi_ub_max  = ndvi_ub_quant[[2]]; writeRaster(ndvi_ub_max, paste0(ndvi_ub_output, 'ndvi_ub_2016-2023_', str_pad(m, 2, pad='0', side='left'), '_max_0.975.tif'), overwrite=TRUE)
    }

    if (i == 12){

        # special site (Yanco upscaled data)
        sm_fl = list.files(path2upscale, full.names=TRUE)
        
        for (m in 1:12){

            # get monthly data during 2016-2021
            month_idx     = which(format(DOI, '%m') == str_pad(m, 2, pad='0', side='left'))
            chosen_DOI    = DOI[month_idx]

            # get files that are in the DOI
            sm_select_idx = as.Date(str_sub(sm_fl, -12, -5), '%Y%m%d') %in% chosen_DOI
            chosen_sm_fl  = sm_fl[sm_select_idx]

            # output path
            sm_output     = paste0(out_path, sitename, '/sm_upscaled/')
            if (!dir.exists(sm_output)) dir.create(sm_output, recursive=TRUE)

            sm_stk   = rast(chosen_sm_fl)
            sm_quant = quantile(sm_stk, probs=c(0.025,0.975), na.rm=TRUE)

            sm_min   = sm_quant[[1]]; writeRaster(sm_min, paste0(sm_output, 'sm_2016-2021_', str_pad(m, 2, pad='0', side='left'), '_min_0.025.tif'), overwrite=TRUE)
            sm_max   = sm_quant[[2]]; writeRaster(sm_max, paste0(sm_output, 'sm_2016-2021_', str_pad(m, 2, pad='0', side='left'), '_max_0.975.tif'), overwrite=TRUE)
        }
    }
}
