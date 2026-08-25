#!/usr/bin/env Rscript
# Script: 3_data_fusion_lst_h8.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 3_data_fusion_lst_h8.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/3_data_fusion_lst_h8.R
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

method = 'zero bias'

PROJ_LATLON = '+proj=longlat +datum=WGS84' # proj info

# himawari data
hima_masked = paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/2_himawari_lst_masked/', site_df$sitename[k], '/')
hima_interp = paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/2_himawari_lst_interp/', site_df$sitename[k], '/')

# landsat data
landsat_masked = paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_lst_masked_UTCtime/', site_df$sitename[k], '/')
landsat_interp = paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_lst_interp/', site_df$sitename[k], '/')

# specify the output and tmp paths
out_dir = paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_lst/', site_df$sitename[k], '/')
tmp_path = paste0('/datasets/work/d61-af-soilmoisture/work/tmp/', site_df$sitename[k], '/ubESTARFM/')

if (!dir.exists(tmp_path)) dir.create(tmp_path, recursive=TRUE)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive=TRUE)

# landsat data for training
train_lsat = list.files(landsat_masked, full.names=TRUE)
# because the landsat data is a combination of 8 and 9, we need to sort the data by date
lsat_time  = as.POSIXct(str_sub(train_lsat, -19, -5), format='%Y%m%dT%H%M%S', tz='UTC')
train_lsat_ordered = train_lsat[order(lsat_time)]
lsat_time_ordered = lsat_time[order(lsat_time)]

# match the landsat time to the closest 10-min interval
time_rounddown = format(datetimeutils::roundPOSIXt(lsat_time_ordered, '10 min'), '%H%M')[1]
lsat_10min     = as.POSIXct(paste0(str_sub(train_lsat_ordered, -19, -12), 'T', time_rounddown), format='%Y%m%dT%H%M', tz='UTC')

# check the file size and time period
valid_idx  = which(file.info(train_lsat_ordered)$size > 2.5e6 & 
                   lsat_time_ordered >= as.POSIXct('2015-08-01', tz='UTC') & 
                   lsat_time_ordered < as.POSIXct('2024-02-29', tz='UTC'))

# further check if himawari files satisfies clear-sky requirements
hima_files = paste0(hima_masked, format(lsat_10min[valid_idx], 'AHI_ANU_LSTv1.4.1_cloudrm_%Y%m%dT%H%M.nc'))
hima_stk   = rast(hima_files)

clear_idx  = c()
for (i in 1:nlyr(hima_stk)){

    rst_pixel = as.vector(hima_stk[[i]])

    if (length(na.omit(rst_pixel)) > 6.6e5){

        print(paste0('this scene is near clear: ', hima_files[i]))
        clear_idx = c(clear_idx, i)
    }
}

# combine the filtered index of landsat and himawari
valid_idx = valid_idx[clear_idx]

# data for training
# use temporally interpolated data
chosen_lsat = paste0(landsat_interp, format(lsat_10min[valid_idx], 'Landsat_LST_SW_interp_%Y%m%d.tif'))
chosen_hima = paste0(hima_interp, format(lsat_10min[valid_idx], 'AHI_ANU_LSTv1.4.1_interp_%Y%m%dT%H%M.nc'))

# data for prediction
pred_hima_day = list.files(hima_interp, pattern='AHI_ANU_LSTv1.4.1')
pred_hima_day_fullname = list.files(hima_interp, pattern='AHI_ANU_LSTv1.4.1', full.names=TRUE)

# output names
out_name  = paste0(out_dir, str_replace(pred_hima_day, 'AHI_ANU_', 'ubESTARFM_'))
out_name  = str_replace(out_name, 'v1.4.1_interp', '_100m')
out_name  = str_replace(out_name, '.nc$', '.tif')
pred_time = as.POSIXct(str_sub(pred_hima_day, -16, -4), format='%Y%m%dT%H%M', tz='UTC')

# start estarfm
print('start to perform the spatiotemporal fusion')
for (t in 1:(length(chosen_lsat)-1)){

	# data fusion for LST
	l_pair = chosen_lsat[c(t, t+1)]
    h_pair = chosen_hima[c(t, t+1)]

	print(list(l_pair, h_pair))

    # filter out the time period located within the pairs
    pred_idx = which(pred_time >= lsat_10min[valid_idx[t]] & pred_time < lsat_10min[valid_idx[t+1]])

    for (tt in 1:length(pred_idx)){

        # data fusion using unbiased estarfm
        fused_rst = ubESTARFM(w = 25, DN_min = 250, DN_max = 350, patch_long = 200,
                    tmp_path=tmp_path, out_path=out_name[pred_idx][tt], method=method,
                    rst_fine1 = raster(l_pair[1]), rst_fine2 = raster(l_pair[2]), rst_coarse1 = raster(h_pair[1]), 
                    rst_coarse2 = raster(h_pair[2]), rst_coarse0 = raster(pred_hima_day_fullname[pred_idx][tt]))

        hima_mask_rst    = raster(pred_hima_day_fullname[pred_idx][tt])
        fused_masked_rst = mask(fused_rst, mask = hima_mask_rst, filename=out_name[pred_idx][tt], overwrite=TRUE)
        file.remove(paste0(out_name[pred_idx][tt], '.aux.xml'))
    }
}
