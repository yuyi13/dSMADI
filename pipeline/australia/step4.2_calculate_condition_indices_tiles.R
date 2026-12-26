#!/usr/bin/env Rscript
# Script: 4_calc_multi_ci_local.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 4_calc_multi_ci_local.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/4_calc_multi_ci_local.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   calculate different CIs at local scales
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-07-23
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

path2cond         = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/local/'
path2cond_smap    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/aus/smap/'
path2cond_grafs   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/aus/grafs/'
path2lst_100m     = '/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_lst/'
path2ndvi_100m    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi/'
path2ndvi_100m_ub = '/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi_ubestarfm/'
path2smap         = '/datasets/work/d61-af-soilmoisture/work/SatelliteSM/SMAP/global_daily_0.1deg_v2/'
path2grafs        = '/datasets/work/d61-af-soilmoisture/work/agri_drought/S-GRAFS/SM_vol_1km/'

# save output in scratch because we don't have space...
out_path          = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_multi_ci_local/'

foreach (i = 1:nrow(site_df), .packages=c('terra', 'ncdf4')) %dopar% {

    # get the site name
    site_df  = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')
    sitename = site_df$sitename[i]
    print(paste0('Processing site: ', sitename))

    DOI = seq(as.Date('2016-01-01'), as.Date('2024-01-14'), by='day')

    roi_100m   = rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res=0.001, crs='+proj=longlat +datum=WGS84')
    roi_100m[] = NA

    output   = paste0(out_path, sitename, '/')
    #if (!dir.exists(paste0(output, 'smci/daily'))) dir.create(paste0(output, 'smci/daily'), recursive=TRUE)
    if (!dir.exists(paste0(output, 'rsmci/daily'))) dir.create(paste0(output, 'rsmci/daily'), recursive=TRUE)
    if (!dir.exists(paste0(output, 'rsmci_grafs/daily'))) dir.create(paste0(output, 'rsmci_grafs/daily'), recursive=TRUE)
    if (!dir.exists(paste0(output, 'tci/daily'))) dir.create(paste0(output, 'tci/daily'), recursive=TRUE)
    if (!dir.exists(paste0(output, 'rtci/daily'))) dir.create(paste0(output, 'rtci/daily'), recursive=TRUE)
    if (!dir.exists(paste0(output, 'vci/daily'))) dir.create(paste0(output, 'vci/daily'), recursive=TRUE)
    if (!dir.exists(paste0(output, 'vci_ub/daily'))) dir.create(paste0(output, 'vci_ub/daily'), recursive=TRUE)

    # calc condition index
    for (k in 1:length(DOI)){

        month_str = format(DOI[k], '%m')

        # monthly condition index
        smap_max    = rast(paste0(path2cond_smap, 'smap_2016-2023_', month_str, '_max_0.975.tif')); smap_max_roi = project(smap_max, roi_100m, method='bilinear')
        smap_min    = rast(paste0(path2cond_smap, 'smap_2016-2023_', month_str, '_min_0.025.tif')); smap_min_roi = project(smap_min, roi_100m, method='bilinear')
        grafs_max   = rast(paste0(path2cond_grafs, 'grafs_2016-2023_', month_str, '_max_0.975.tif')); grafs_max_roi = project(grafs_max, roi_100m, method='bilinear')
        grafs_min   = rast(paste0(path2cond_grafs, 'grafs_2016-2023_', month_str, '_min_0.025.tif')); grafs_min_roi = project(grafs_min, roi_100m, method='bilinear')
        
        lst_max     = rast(paste0(path2cond, sitename, '/lst/lst_2016-2023_', month_str, '_max_0.975.tif'))
        lst_min     = rast(paste0(path2cond, sitename, '/lst/lst_2016-2023_', month_str, '_min_0.025.tif'))
        ndvi_max    = rast(paste0(path2cond, sitename, '/ndvi/ndvi_2016-2023_', month_str, '_max_0.975.tif'))
        ndvi_min    = rast(paste0(path2cond, sitename, '/ndvi/ndvi_2016-2023_', month_str, '_min_0.025.tif'))
        ndvi_ub_max = rast(paste0(path2cond, sitename, '/ndvi_ub/ndvi_ub_2016-2023_', month_str, '_max_0.975.tif'))
        ndvi_ub_min = rast(paste0(path2cond, sitename, '/ndvi_ub/ndvi_ub_2016-2023_', month_str, '_min_0.025.tif'))

        smap_file    = paste0(path2smap, format(DOI[k], 'SMAP_L2SMP_10km_daily_%Y%m%d.nc'))
        grafs_file   = paste0(path2grafs, format(DOI[k], 'soil_moisture_vol_1km_%Y%m%d.nc'))
        lst_file     = list.files(paste0(path2lst_100m, sitename), pattern=paste0('ubESTARFM_LST_100m_', format(DOI[k], '%Y%m%d')), full.names=TRUE)
        ndvi_file    = paste0(path2ndvi_100m, sitename, format(DOI[k], '/ESTARFM_NDVI_NBAR_100m_%Y%m%d.tif'))
        ndvi_ub_file = paste0(path2ndvi_100m_ub, sitename, format(DOI[k], '/ubESTARFM_NDVI_NBAR_100m_%Y%m%d.tif'))

        if (file.exists(smap_file) & file.exists(grafs_file) & file.exists(lst_file) & file.exists(ndvi_file)){
            
            # smap
            smap     = rast(smap_file)
            smap_roi = project(smap, roi_100m, method='bilinear')
            
            # smci
            #smci     = (smap_roi - smap_min_roi) / (smap_max_roi - smap_min_roi)
            #smci[smci > 0.975] = 0.975; smci[smci < 0.025] = 0.025
            #writeRaster(smci, paste0(output, 'smci/daily/SMCI_SMAP_10km_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)
            
            # reserved smci
            rsmci    = (smap_max_roi - smap_roi) / (smap_max_roi - smap_min_roi)
            rsmci[rsmci > 0.975] = 0.975; rsmci[rsmci < 0.025] = 0.025
            writeRaster(rsmci, paste0(output, 'rsmci/daily/rSMCI_SMAP_10km_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)

            # grafs
            grafs    = rast(grafs_file)[[1]]
            grafs_roi= project(grafs, roi_100m, method='bilinear')

            # reserved rsmci from grafs
            rsmci_grafs = (grafs_max_roi - grafs_roi) / (grafs_max_roi - grafs_min_roi)
            rsmci_grafs[rsmci_grafs > 0.975] = 0.975; rsmci_grafs[rsmci_grafs < 0.025] = 0.025
            writeRaster(rsmci_grafs, paste0(output, 'rsmci_grafs/daily/rSMCI_S-GRAFS_1km_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)

            # lst
            lst      = rast(lst_file)
            
            # tci
            tci      = (lst_max - lst) / (lst_max - lst_min)
            tci[tci > 0.975] = 0.975; tci[tci < 0.025] = 0.025
            writeRaster(tci, paste0(output, 'tci/daily/TCI_ubESTARFM_100m_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)

            # reserved tci
            rtci     = (lst - lst_min) / (lst_max - lst_min)
            rtci[rtci > 0.975] = 0.975; rtci[rtci < 0.025] = 0.025
            writeRaster(rtci, paste0(output, 'rtci/daily/rTCI_ubESTARFM_100m_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)

            # vegetation
            ndvi     = rast(ndvi_file)
            vci      = (ndvi - ndvi_min) / (ndvi_max - ndvi_min)
            vci[vci > 0.975] = 0.975; vci[vci < 0.025] = 0.025
            writeRaster(vci, paste0(output, 'vci/daily/VCI_ESTARFM_100m_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)

            ndvi_ub  = rast(ndvi_ub_file)
            vci_ub   = (ndvi_ub - ndvi_ub_min) / (ndvi_ub_max - ndvi_ub_min)
            vci_ub[vci_ub > 0.975] = 0.975; vci_ub[vci_ub < 0.025] = 0.025
            writeRaster(vci_ub, paste0(output, 'vci_ub/daily/VCI_ubESTARFM_100m_', format(DOI[k], '%Y%m%d'), '.tif'), overwrite=TRUE)
        }
    }
}
