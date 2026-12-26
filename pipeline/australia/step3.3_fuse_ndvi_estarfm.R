#!/usr/bin/env Rscript
# Script: 3_data_fusion_ndvi_nbar.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 3_data_fusion_ndvi_nbar.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/3_data_fusion_ndvi_nbar.R
# Dependencies: R packages and external tools documented in the script body.

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
source('/datasets/work/d61-af-soilmoisture/work/users/yu/git_repo/ubESTARFM/0_algorithm/ubESTARFM.R')
library(terra)
library(stringr)
library(datetimeutils)
library(foreach)
library(doParallel)

site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

# parallel computing
cl = makeCluster(25)
registerDoParallel(cl)

# get the site index from command line
args = commandArgs(trailingOnly=TRUE)
k = as.numeric(args[1])

method = 'baseline'

PROJ_LATLON = '+proj=longlat +datum=WGS84' # proj info

# modis data
mdis_masked = paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/2_modis_ndvi_nbar/', site_df$sitename[k], '/')

# landsat data
landsat_masked = paste0('/scratch3/yu071/agri_drought/gadi_data/1_landsat_ndvi_masked/', site_df$sitename[k], '/')
landsat_interp = paste0('/scratch3/yu071/agri_drought/gadi_data/1_landsat_ndvi_interp/', site_df$sitename[k], '/')

# specify the output and tmp paths
out_dir  = paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi/', site_df$sitename[k], '/')
tmp_path = paste0('/datasets/work/d61-af-soilmoisture/work/tmp/ndvi/', site_df$sitename[k], '/ubESTARFM/')

if (!dir.exists(tmp_path)) dir.create(tmp_path, recursive=TRUE)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive=TRUE)

# landsat data for training
train_lsat = list.files(landsat_masked, full.names=TRUE)
# because the landsat data is a combination of 8 and 9, we need to sort the data by date
lsat_time  = as.POSIXct(str_sub(train_lsat, -12, -5), format='%Y%m%d', tz='UTC')
train_lsat_ordered = train_lsat[order(lsat_time)]
lsat_time_ordered = lsat_time[order(lsat_time)]

# check the file size and time period
valid_idx  = which(file.info(train_lsat_ordered)$size > 2.5e6 & 
                   lsat_time_ordered >= as.POSIXct('2015-08-01', tz='UTC') & 
                   lsat_time_ordered < as.POSIXct('2024-03-31', tz='UTC'))

# further check if mdiswari files satisfies clear-sky requirements
mdis_files = paste0(mdis_masked, format(lsat_time_ordered[valid_idx], 'MCD43A4_NDVI_NBAR_%Y%m%d.tif'))
mdis_stk   = rast(mdis_files)

clear_idx  = c()
for (i in 1:nlyr(mdis_stk)){

    rst_pixel = as.vector(mdis_stk[[i]])

    if (length(na.omit(rst_pixel)) > 6.6e5){

        print(paste0('this scene is near clear: ', mdis_files[i]))
        clear_idx = c(clear_idx, i)
    }
}

# combine the filtered index of landsat and mdiswari
valid_idx = valid_idx[clear_idx]

# data for training
# use temporally interpolated data
chosen_lsat = paste0(landsat_interp, format(lsat_time_ordered[valid_idx], 'Landsat_NDVI_NBAR_interp_%Y%m%d.tif'))
# MODIS NBAR data already had temporal interpolation
chosen_mdis = paste0(mdis_masked, format(lsat_time_ordered[valid_idx], 'MCD43A4_NDVI_NBAR_%Y%m%d.tif'))

# data for prediction
pred_mdis_day = list.files(mdis_masked, pattern='MCD43A4_NDVI_NBAR')
pred_mdis_day_fullname = list.files(mdis_masked, pattern='MCD43A4_NDVI_NBAR', full.names=TRUE)

# output names
out_name  = paste0(out_dir, str_replace(pred_mdis_day, 'MCD43A4_NDVI_NBAR', 'ESTARFM_NDVI_NBAR_100m'))
pred_time = as.POSIXct(str_sub(pred_mdis_day, -12, -5), format='%Y%m%d', tz='UTC')

# start estarfm
print('start to perform the spatiotemporal fusion')
for (t in 1:(length(chosen_lsat)-1)){

	# data fusion for LST
	l_pair = chosen_lsat[c(t, t+1)]
    m_pair = chosen_mdis[c(t, t+1)]

	print(list(l_pair, m_pair))

    # filter out the time period located within the pairs
    pred_idx = which(pred_time >= lsat_time_ordered[valid_idx[t]] & pred_time < lsat_time_ordered[valid_idx[t+1]])

    for (tt in 1:length(pred_idx)){

        # data fusion using unbiased estarfm
        fused_rst = ubESTARFM(w = 25, DN_min = -1, DN_max = 1, patch_long = 200,
                    tmp_path=tmp_path, out_path=out_name[pred_idx][tt], method=method,
                    rst_fine1 = raster(l_pair[1]), rst_fine2 = raster(l_pair[2]), rst_coarse1 = raster(m_pair[1]), 
                    rst_coarse2 = raster(m_pair[2]), rst_coarse0 = raster(pred_mdis_day_fullname[pred_idx][tt]))

        mdis_mask_rst    = raster(pred_mdis_day_fullname[pred_idx][tt])
        fused_masked_rst = mask(fused_rst, mask = mdis_mask_rst, filename=out_name[pred_idx][tt], overwrite=TRUE)
        file.remove(paste0(out_name[pred_idx][tt], '.aux.xml'))
    }
}
