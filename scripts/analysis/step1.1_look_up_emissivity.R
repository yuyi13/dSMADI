#!/usr/bin/env Rscript
# Script: 0_emis_lookup.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 0_emis_lookup.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/0_emis_lookup.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   create a look-up table for emissivity
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2025-09-02
# no runable code here, just for reference
##################################################################

library(terra)

site_file = paste0('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')
site_df   = read.csv(site_file); site_df[,13:24] = NA

# broadband emissivity data from UW-Madison
path2emis = '/datasets/work/d61-af-soilmoisture/work/EO_collections/UW-Madison/BaselineFitEmis/broadband_climatology/'

emis_month = seq(as.Date('2000-01-01'), as.Date('2000-12-01'), by='month')

for (m in 1:length(emis_month)){
    
    mm = format(emis_month[m], '%m')
    emis_file = paste0(path2emis,'global_emis_broadband_2003-2016_', mm, '_climatology.tif')

    e_rst = rast(emis_file)

    for (i in 1:nrow(site_df)){

        emis_val         = extract(e_rst, cbind(site_df$lon[i], site_df$lat[i]))
        site_df[i, m+12] = emis_val
    }

    print(paste0('Finish for month ', mm))
}

site_df[,13:24] <- round(site_df[,13:24], 5)
write.table(site_df, site_file, sep=',', row.names=FALSE, quote=FALSE)
