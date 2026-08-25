#!/usr/bin/env Rscript
# Script: 4_ci_local_weekly_comp.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 4_ci_local_weekly_comp.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/4_ci_local_weekly_comp.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   weekly median composite of each CI for local sites
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-07-25
# no runable code here, just for reference
##################################################################

library(terra)
library(stringr)
library(foreach)
library(doParallel)

# parallel computing
cl = makeCluster(16)
registerDoParallel(cl)

site_df = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

path2smadi = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_smadi_local_logScaling/'
path2ci    = '/datasets/work/d61-af-soilmoisture/work/agri_drought/4_multi_ci_local/'

DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by=7)

#foreach (i = 1:nrow(site_df), .packages=c('terra', 'ncdf4', 'stringr')) %dopar% {

# pass the argument as site index
args = commandArgs(trailingOnly=TRUE)
i = as.numeric(args[1])

    # get the site name
    site_df  = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')
    sitename = site_df$sitename[i]
    print(paste0('Processing site: ', sitename))

    if (!dir.exists(paste0(path2smadi, 'S-GRAFS/weekly/ubestarfm/', sitename))) dir.create(paste0(path2smadi, 'S-GRAFS/weekly/ubestarfm/', sitename), recursive=TRUE)

    path2ci_site = paste0(path2ci, sitename, '/')

    if (!dir.exists(paste0(path2ci_site, 'rsmci_grafs/weekly'))) dir.create(paste0(path2ci_site, 'rsmci_grafs/weekly'), recursive=TRUE)
    if (!dir.exists(paste0(path2ci_site, 'rtci/weekly'))) dir.create(paste0(path2ci_site, 'rtci/weekly'), recursive=TRUE)
    if (!dir.exists(paste0(path2ci_site, 'vci_ub/weekly'))) dir.create(paste0(path2ci_site, 'vci_ub/weekly'), recursive=TRUE)
    
    foreach (k = 1:length(DOI), .packages=c('terra', 'ncdf4', 'stringr')) %dopar% {
        
        roi_100m   = rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res=0.001, crs='EPSG:4326')
        roi_100m[] = NA

        # get the week dates
        week_dates   = format(seq(DOI[k], DOI[k]+6, by='day'), '%Y%m%d')
        
        ## SMADI (S-GRAFS)
        # list smadi in the week
        smadi_fl     = list.files(paste0(path2smadi, 'S-GRAFS/daily/ubestarfm/', sitename), full.names=TRUE, pattern = paste(week_dates, collapse='|'))
        smadi_stk    = rast(smadi_fl)

        # weekly median composite; 50 percentile
        smadi_weekly = app(smadi_stk, fun=quantile, probs=0.50, na.rm=TRUE)

        writeCDF(smadi_weekly, 
                 filename=paste0(path2smadi, 'S-GRAFS/weekly/ubestarfm/', sitename, '/', 
                          format(DOI[k], 'SMADI_ubESTARFM_weekly_100m_%Y%m%d.nc')), 
                 varname='SMADI',
                 zname='time',
                 compression=9, missval=NA, overwrite=TRUE)

        comment =
        "        
        ## rSMCI (S-GRAFS)
        # list rsmci in the week
        rsmci_fl  = list.files(paste0(path2ci_site, 'rsmci_grafs/daily'), full.names=TRUE, pattern = paste(week_dates, collapse='|'))

        if (length(rsmci_fl) > 0) {
            
            # weekly median composite; 50 percentile
            rsmci_stk    = rast(rsmci_fl)
            rsmci_weekly = app(rsmci_stk, fun=quantile, probs=0.50, na.rm=TRUE)
            
        } else {

            rsmci_weekly = rast(roi_100m)
            rsmci_weekly[] = NA
        }

        writeCDF(rsmci_weekly, filename=paste0(path2ci_site, format(DOI[k], 'rsmci_grafs/weekly/rSMCI_S-GRAFS_100m_%Y%m%d.nc')), 
                 varname = 'rSMCI',
                 zname = 'time',
                 compression = 9, missval = NA, overwrite = TRUE)

        ## rTCI
        # list rtci in the week
        rtci_fl  = list.files(paste0(path2ci_site, 'rtci/daily'), full.names=TRUE, pattern = paste(week_dates, collapse='|'))
        rtci_stk = rast(rtci_fl)

        # lst is usually more severely affected by cloud cover
        # filter the raster stack, retain the layers with more than 66% of valid pixels
        valid_layers  = apply(as.array(rtci_stk), 3, function(x) sum(!is.na(x)) > 0.66 * ncell(x))
        
        if (sum(valid_layers) >= 2) { # at least 2 layers are valid
            
            # weekly median composite; 50 percentile
            rtci_stk     = rtci_stk[[valid_layers]]
            rtci_weekly  = app(rtci_stk, fun=quantile, probs=0.50, na.rm=TRUE)
            
        } else {
            
            rtci_weekly  = rast(roi_100m)
            rtci_weekly[]= NA
        }

        writeCDF(rtci_weekly, filename=paste0(path2ci_site, format(DOI[k], 'rtci/weekly/rTCI_ubESTARFM_100m_%Y%m%d.nc')), 
                 varname = 'rTCI',
                 zname = 'time',
                 compression = 9, missval = NA, overwrite = TRUE)

        ## VCI
        # list unbiased vci in the week
        vci_ub_fl = list.files(paste0(path2ci_site, 'vci_ub/daily'), full.names=TRUE, pattern = paste(week_dates, collapse='|'))

        if (length(vci_ub_fl) > 0) {
            
            # weekly median composite; 50 percentile
            vci_ub_stk    = rast(vci_ub_fl)
            vci_ub_weekly = app(vci_ub_stk, fun=quantile, probs=0.50, na.rm=TRUE)
            
        } else {

            vci_ub_weekly = rast(roi_100m)
            vci_ub_weekly[] = NA
        }

        writeCDF(vci_ub_weekly, filename=paste0(path2ci_site, format(DOI[k], 'vci_ub/weekly/VCI_ubESTARFM_100m_%Y%m%d.nc')), 
                 varname = 'VCI',
                 zname = 'time',
                 compression = 9, missval = NA, overwrite = TRUE)

        ## SMADI (SMAP)
        # list smadi in the week
        smadi_fl     = list.files(paste0(path2smadi, 'daily/ubestarfm/', sitename), full.names=TRUE, pattern = paste(week_dates, collapse='|'))
        smadi_stk    = rast(smadi_fl)

        # weekly median composite; 50 percentile
        smadi_weekly = app(smadi_stk, fun=quantile, probs=0.50, na.rm=TRUE)

        writeCDF(smadi_weekly, 
                 filename=paste0(path2smadi, 'weekly/ubestarfm/', sitename, '/', 
                          format(DOI[k], '%Y%m%d'), '_SMADI_SMAP+MODIS+Himawari_weekly_100m.nc'), 
                 varname='SMADI',
                 zname='time',
                 compression=9, missval=NA, overwrite=TRUE)

        ## rSMCI (SMAP)
        # list rsmci in the week
        rsmci_fl  = list.files(paste0(path2ci_site, 'rsmci/daily'), full.names=TRUE, pattern = paste(week_dates, collapse='|'))
        rsmci_stk = rast(rsmci_fl)

        # weekly median composite; 50 percentile
        rsmci_weekly = app(rsmci_stk, fun=quantile, probs=0.50, na.rm=TRUE)

        writeCDF(rsmci_weekly, filename=paste0(path2ci_site, format(DOI[k], 'rsmci/weekly/rSMCI_SMAP_100m_%Y%m%d.nc')), 
                 varname = 'rSMCI',
                 zname = 'time',
                 compression = 9, missval = NA, overwrite = TRUE)
        "
    }
