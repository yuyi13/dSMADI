#!/usr/bin/env Rscript
# Script: 4_extract_in_situ_data.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 4_extract_in_situ_data.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/4_extract_in_situ_data.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   extract in-situ time series data from OzFlux
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-09-04
# no runable code here, just for reference
##################################################################

library(terra)
library(ncdf4)
library(stringr)
library(lubridate)
library(foreach)
library(doParallel)

# parallel computing
cl = makeCluster(12)
registerDoParallel(cl)

site_df           = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

path2flux         = '/datasets/work/d61-af-soilmoisture/work/OzFlux/L3/'
path2lst_h8       = '/datasets/work/d61-af-soilmoisture/work/agri_drought/2_himawari_lst_masked/'
path2lst_100m     = '/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_lst/'
path2ndvi_nbar    = '/datasets/work/d61-af-soilmoisture/work/MODIS_data/MCD43A4_BRDF/NDVI/'
path2ndvi_100m    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi/'
path2ndvi_100m_ub = '/datasets/work/d61-af-soilmoisture/work/agri_drought/3_downscaled_ndvi_ubestarfm/'
path2smadi_5km    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/1_smadi_aus_10amlocal_5km/daily_logScaling/'
path2smadi_100m   = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/S-GRAFS/daily/ubestarfm/' # unbiased version
out_path          = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_extracted/in_situ/extracted/'

if (!dir.exists(out_path)) dir.create(out_path, recursive=TRUE)

# variables we want to extract
# longwave radiation (up and down)
# emissivity (MODIS lookup table)
# In-situ LST (calculated from longwave radiation)
# soil moisture (in-situ)
# SMAP SM (9 km)
# Himawari LST (2 km)
# NBAR NDVI (MODIS; nadir)
# ubESTARFM LST (100 m)
# ESTARFM NDVI (100 m)
# In-situ SMADI (in-situ LST, in-situ SM, nadir NDVI)
# 5 km SMADI (Himawari LST, SMAP SM, nadir NDVI)
# 100 m SMADI (ubESTARFM LST, SMAP SM, ESTARFM NDVI)

foreach (i = 1:nrow(site_df), .packages=c('terra', 'ncdf4', 'stringr', 'lubridate')) %dopar% {

    sitename = site_df$sitename[i]
    print(sitename)

    if (i == 4){ # Gatum Pasture

        fl = list.files(paste0(path2flux, sitename), pattern='L3.nc', full.names=TRUE)
        flux_time = LW_u = LW_d = surface_sm = NULL

        for (j in 1:3){ # only 2017-2019; three years
            
            nc_file           = nc_open(fl[j])
            flux_time_single  = ncvar_get(nc_file, 'time')
            LW_u_single       = ncvar_get(nc_file, 'Flu')
            LW_d_single       = ncvar_get(nc_file, 'Fld')
            surface_sm_single = ncvar_get(nc_file, 'Sws')

            flux_time  = c(flux_time, flux_time_single)
            LW_u       = c(LW_u, LW_u_single)
            LW_d       = c(LW_d, LW_d_single)
            surface_sm = c(surface_sm, surface_sm_single)

            nc_close(nc_file)
        }

    } else { # the other sites

        nc_file    = nc_open(paste0(path2flux, sitename, '_L3.nc'))
        flux_time  = ncvar_get(nc_file, 'time')
        LW_u       = ncvar_get(nc_file, 'Flu')
        LW_d       = ncvar_get(nc_file, 'Fld')
        surface_sm = ncvar_get(nc_file, 'Sws')

        nc_close(nc_file)
    }

    ofile = paste0(out_path, site_df$sitename[i], '_extracted_data.csv')
    basic = data.frame(matrix(nrow=0, ncol=13))
    colnames(basic) = c('time_utc', 'LW_u', 'LW_d', 'emis', 'lst_in_situ', 'sm_in_situ', 
                        'lst_h8', 'ndvi_nbar', 'lst_100m', 'ndvi_100m', 'ndvi_ub_100m', 'smadi_5km', 'smadi_100m')
    write.table(basic, ofile, row.names=FALSE, sep=',', quote=FALSE)

    TZ           = site_df$standard_timezone[i]
    local_time   = as.POSIXct('1800-01-01, 00:00:00', tz=TZ) + seconds(flux_time*3600*24)

    # TOI for specific site, which was adjusted using himawari/landsat coincident time
    lst_filename = list.files(paste0(path2lst_h8, sitename), pattern='AHI_ANU_LSTv1.4.1_cloudrm_')
    TOIs_lst     = as.POSIXct(str_sub(lst_filename, -16, -4), format='%Y%m%dT%H%M', tz='GMT')
    time_idx     = which(TOIs_lst >= as.POSIXct('2016-01-01 00:00', tz=TZ) & TOIs_lst <= as.POSIXct('2023-12-31 23:50', tz=TZ))
    TOIs         = TOIs_lst[time_idx]

    for (k in 1:length(TOIs)){

        # emis value using lookup table
        month_colval = as.numeric(format(TOIs[k], '%m')) + 12
        emis_monthly = site_df[i, month_colval]

        # in-situ variables
        timeInterval = c(TOIs[k] - seconds(600), TOIs[k] + seconds(600)) # +-10-min window
        whichT       = which(local_time >= timeInterval[1] & local_time <= timeInterval[2])
        
        if (length(whichT) == 0) {
            
            rad_u_TOI = NA
            rad_d_TOI = NA
            sm_TOI    = NA

        } else {

            rad_u_TOI = LW_u[whichT]
            rad_d_TOI = LW_d[whichT]
            sm_TOI    = surface_sm[whichT]
        }

        # derive lst
        flux_ts       = ((rad_u_TOI - (1 - emis_monthly) * rad_d_TOI) / (5.670374e-8 * emis_monthly)) ^ (1/4)

        # lst_h8 and ndvi_nbar
        lst_file      = list.files(paste0(path2lst_h8, sitename), pattern=format(TOIs[k], 'AHI_ANU_LSTv1.4.1_cloudrm_%Y%m%d'), full.names=TRUE)
        ndvi_file     = paste0(path2ndvi_nbar, format(TOIs[k], '%Y%m%d_MCD43A4_NDVI_AusSubset.tif'))

        # 100 m lst and ndvi
        lst_100m      = list.files(paste0(path2lst_100m, sitename), pattern=format(TOIs[k], 'ubESTARFM_LST_100m_%Y%m%d'), full.names=TRUE)
        ndvi_100m     = paste0(path2ndvi_100m, sitename, format(TOIs[k], '/ESTARFM_NDVI_NBAR_100m_%Y%m%d.tif'))
        ndvi_ub_100m  = paste0(path2ndvi_100m_ub, sitename, format(TOIs[k], '/ubESTARFM_NDVI_NBAR_100m_%Y%m%d.tif'))

        # smadi 5 km and 100 m
        smadi_5km     = paste0(path2smadi_5km, format(TOIs[k], '%Y%m%d_SMADI_SMAP+Himawari+MODIS_daily_5km_logScaling.nc'))
        smadi_100m    = paste0(path2smadi_100m, sitename, format(TOIs[k], '/SMADI_ubESTARFM_100m_%Y%m%d.tif'))
        
        if (length(lst_file) == 0   | !file.exists(ndvi_file) | 
            length(lst_100m) == 0   | !file.exists(ndvi_100m) |
            !file.exists(smadi_5km) | !file.exists(smadi_100m)){

            print(paste(' ---- No file for NDVI or SMADI at ', TOIs[k]))
            lst_h8_val       = NA
            ndvi_nbar_val    = NA
            lst_100m_val     = NA
            ndvi_100m_val    = NA
            ndvi_ub_100m_val = NA
            smadi_5km_val    = NA
            smadi_100m_val   = NA

        } else {
            
            lst_h8_rst       = rast(lst_file)
            ndvi_nbar_rst    = rast(ndvi_file)
            lst_100m_rst     = rast(lst_100m)
            ndvi_100m_rst    = rast(ndvi_100m)
            ndvi_ub_100m_rst = rast(ndvi_ub_100m)
            smadi_5km_rst    = rast(smadi_5km)
            smadi_100m_rst   = rast(smadi_100m)

            lst_h8_val       = terra::extract(lst_h8_rst, site_df[i, c('lon', 'lat')])
            ndvi_nbar_val    = terra::extract(ndvi_nbar_rst, site_df[i, c('lon', 'lat')])
            lst_100m_val     = terra::extract(lst_100m_rst, site_df[i, c('lon', 'lat')])
            ndvi_100m_val    = terra::extract(ndvi_100m_rst, site_df[i, c('lon', 'lat')])
            ndvi_ub_100m_val = terra::extract(ndvi_ub_100m_rst, site_df[i, c('lon', 'lat')])
            smadi_5km_val    = terra::extract(smadi_5km_rst, site_df[i, c('lon', 'lat')])
            smadi_100m_val   = terra::extract(smadi_100m_rst, site_df[i, c('lon', 'lat')])
        }

        write.table(cbind(format(TOIs[k], '%Y-%m-%d %H:%M'), 
                    round(rad_u_TOI, 3), round(rad_d_TOI, 3), round(emis_monthly, 3), 
                    round(flux_ts, 3), round(sm_TOI, 3), 
                    round(lst_h8_val[2], 3), round(ndvi_nbar_val[2], 3),
                    round(lst_100m_val[2], 3), round(ndvi_100m_val[2], 3), round(ndvi_ub_100m_val[2], 3),
                    round(smadi_5km_val[2], 3), round(smadi_100m_val[2], 3)),
                    ofile, quote=FALSE, row.names=FALSE, col.names=FALSE, sep=',', append=TRUE)
    }
}
