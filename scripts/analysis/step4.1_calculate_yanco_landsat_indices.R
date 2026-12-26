#!/usr/bin/env Rscript
# Script: 5_landsat_multi_ci_Yanco.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 5_landsat_multi_ci_Yanco.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/5_landsat_multi_ci_Yanco.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   calculate SMADI time series for Yanco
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

# condition index
path2cond_aus  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/aus/'
path2cond_local= '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/local/'
path2cond_sm   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/local/Yanco/sm_upscaled/'

path2lst_lan   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_lst_masked/'
path2ndvi_lan  = '/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_ndvi_masked/'
path2sm_up     = '/datasets/work/d61-af-soilmoisture/work/model_averaging/4_upscaled_sm/100m/global/rf/'

out_path       = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_Yanco_validation/ci_raw/'

i = 12

    sitename = site_df$sitename[i]
    print(paste0('Processing site: ', sitename))

    DOI = seq(as.Date('2016-01-01'), as.Date('2021-12-31'), by='day')

    roi_100m = rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res=0.001, crs='EPSG:4326')
    roi_100m[] = NA

    # calc smadi
    foreach (k = 1:length(DOI), .packages=c('terra')) %dopar% {

        month_str = format(DOI[k], '%m')

        lst_max  = rast(paste0(path2cond_local, sitename, '/lst/lst_2016-2023_', month_str, '_max_0.975.tif'))
        lst_min  = rast(paste0(path2cond_local, sitename, '/lst/lst_2016-2023_', month_str, '_min_0.025.tif'))
        ndvi_max = rast(paste0(path2cond_local, sitename, '/ndvi/ndvi_2016-2023_', month_str, '_max_0.975.tif'))
        ndvi_min = rast(paste0(path2cond_local, sitename, '/ndvi/ndvi_2016-2023_', month_str, '_min_0.025.tif'))
        sm_max   = rast(paste0(path2cond_sm, 'sm_2016-2021_', month_str, '_max_0.975.tif'))
        sm_min   = rast(paste0(path2cond_sm, 'sm_2016-2021_', month_str, '_min_0.025.tif'))

        lst_file = list.files(paste0(path2lst_lan, sitename), pattern=format(DOI[k], '%Y%m%d'), full.names=TRUE)
        ndvi_file= list.files(paste0(path2ndvi_lan, sitename), pattern=format(DOI[k], '%Y%m%d'), full.names=TRUE)
        sm_file  = paste0(path2sm_up, format(DOI[k], 'Upscaled_SM_rf_daily_100m_%Y%m%d.tif'))
        
        if (length(lst_file) > 0){ # check if lst_file exists

            sm       = rast(sm_file)
            rsmci    = (sm_max - sm) / (sm_max - sm_min)
            rsmci[rsmci > 0.975] = 0.975; rsmci[rsmci < 0.025] = 0.025
            writeRaster(rsmci, paste0(out_path, 'rsmci_upscaled/rSMCI_100m_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)

            lst      = rast(lst_file)
            rtci     = (lst - lst_min) / (lst_max - lst_min)
            rtci[rtci > 0.975] = 0.975; rtci[rtci < 0.025] = 0.025
            writeRaster(rtci, paste0(out_path, 'rtci_landsat/rTCI_Landsat_100m_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)

            ndvi     = rast(ndvi_file)
            vci      = (ndvi - ndvi_min) / (ndvi_max - ndvi_min)
            vci[vci > 0.975] = 0.975; vci[vci < 0.025] = 0.025
            writeRaster(vci, paste0(out_path, 'vci_landsat/VCI_Landsat_100m_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)

        } else if (file.exists(sm_file)){

            print(paste0('Some files not found'))
            
            sm       = rast(sm_file)
            rsmci    = (sm_max - sm) / (sm_max - sm_min)
            rsmci[rsmci > 0.975] = 0.975; rsmci[rsmci < 0.025] = 0.025
            writeRaster(rsmci, paste0(out_path, 'rsmci_upscaled/rSMCI_100m_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)
        }
    }
