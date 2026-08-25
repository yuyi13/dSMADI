#!/usr/bin/env Rscript
# Script: 4_ci_local_monthly_comp.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 4_ci_local_monthly_comp.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/4_ci_local_monthly_comp.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   weekly median composite of each CI for local sites
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-02-09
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

path2ci = '/scratch3/yu071/agri_drought/4_multi_ci_local/'

DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by='month')

foreach (i = 1:nrow(site_df), .packages=c('terra', 'ncdf4', 'stringr')) %dopar% {

    # get the site name
    site_df  = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')
    sitename = site_df$sitename[i]
    print(paste0('Processing site: ', sitename))

    roi_100m     = rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res=0.001, crs='+proj=longlat +datum=WGS84')
    roi_100m[]   = NA

    path2ci_site = paste0(path2ci, sitename, '/')

    if (!dir.exists(paste0(path2ci_site, 'tci/monthly'))) dir.create(paste0(path2ci_site, 'tci/monthly'), recursive=TRUE)
    if (!dir.exists(paste0(path2ci_site, 'rtci/monthly'))) dir.create(paste0(path2ci_site, 'rtci/monthly'), recursive=TRUE)
    if (!dir.exists(paste0(path2ci_site, 'vci/monthly'))) dir.create(paste0(path2ci_site, 'vci/monthly'), recursive=TRUE)
    if (!dir.exists(paste0(path2ci_site, 'vci_ub/monthly'))) dir.create(paste0(path2ci_site, 'vci_ub/monthly'), recursive=TRUE)
    if (!dir.exists(paste0(path2ci_site, 'smci/monthly'))) dir.create(paste0(path2ci_site, 'smci/monthly'), recursive=TRUE)
    if (!dir.exists(paste0(path2ci_site, 'rsmci/monthly'))) dir.create(paste0(path2ci_site, 'rsmci/monthly'), recursive=TRUE)

    for (k in 1:length(DOI)){

        comment = "
        # list rsmci in the month
        rsmci_fl      = list.files(paste0(path2ci_site, 'rsmci/daily'), full.names=TRUE, pattern=(format(DOI[k], '%Y%m')))
        rsmci_stk     = rast(rsmci_fl)

        # monthly median composite; 50 percentile
        rsmci_monthly = app(rsmci_stk, fun=quantile, probs=0.50, na.rm=TRUE)

        writeCDF(rsmci_monthly, filename=paste0(path2ci_site, format(DOI[k], 'rsmci/monthly/rSMCI_SMAP_100m_%Y%m%d.nc')), 
                 varname = 'rSMCI',
                 zname = 'time',
                 compression = 9, missval = NA, overwrite = TRUE)
        "

        # list rtci in the month
        rtci_fl       = list.files(paste0(path2ci_site, 'rtci/daily'), full.names=TRUE, pattern=(format(DOI[k], '%Y%m')))
        rtci_stk      = rast(rtci_fl)

        # lst is usually more severely affected by cloud cover
        # filter the raster stack, retain the layers with more than 66% of valid pixels
        valid_layers  = apply(as.array(rtci_stk), 3, function(x) sum(!is.na(x)) > 0.66 * ncell(x))
        
        if (sum(valid_layers) >= 2) { # at least 2 layers are valid
            
            # monthly median composite; 50 percentile
            rtci_stk      = rtci_stk[[valid_layers]]
            rtci_monthly  = app(rtci_stk, fun=quantile, probs=0.50, na.rm=TRUE)
            
        } else {
            
            rtci_monthly  = rast(roi_100m)
            rtci_monthly[]= NA
        }

        writeCDF(rtci_monthly, filename=paste0(path2ci_site, format(DOI[k], 'rtci/monthly/rTCI_ubESTARFM_100m_%Y%m%d.nc')), 
                 varname = 'rTCI',
                 zname = 'time',
                 compression = 9, missval = NA, overwrite = TRUE)

        comment = "
        # list vci_ub in the month, add 14-day lag
        vci_ub_fl         = list.files(paste0(path2ci_site, 'vci_ub/daily'), pattern=(format(DOI[k], '%Y%m')))
        lagged_dates      = as.Date(str_sub(vci_ub_fl, -12, -5), format='%Y%m%d') + 14 # calculate lagged dates
        vci_ub_lag_fl     = paste0(path2ci_site, 'vci_ub/daily/', format(lagged_dates, 'VCI_ubESTARFM_100m_%Y%m%d.tif'))
        vci_ub_lag_fl     = vci_ub_lag_fl[file.exists(vci_ub_lag_fl)] # check if the lagged file exists

        if (length(vci_ub_lag_fl) > 0) {

            vci_ub_lag_stk     = rast(vci_ub_lag_fl)

            # monthly median composite (with 14-day lag); 50 percentile
            vci_ub_lag_monthly = app(vci_ub_lag_stk, fun=quantile, probs=0.50, na.rm=TRUE)
            
        } else {

            vci_ub_lag_monthly = rast(roi_100m)
            vci_ub_lag_monthly[] = NA
        }

        writeCDF(vci_ub_lag_monthly, filename=paste0(path2ci_site, format(DOI[k], 'vci_ub/monthly/VCI_ubESTARFM_100m_%Y%m%d.nc')), 
                 varname = 'VCI_lag',
                 zname = 'time',
                 compression = 9, missval = NA, overwrite = TRUE)
        "
    }
}
