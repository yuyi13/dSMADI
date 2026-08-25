#!/usr/bin/env Rscript
# Script: 0_get_ozflux_data.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 0_get_ozflux_data.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/0_get_ozflux_data.R
# Dependencies: R packages and external tools documented in the script body.

library(ncdf4)
library(stringr)
library(lubridate)

sitelist = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv')

out_path = '/datasets/work/d61-af-soilmoisture/work/wind/OzFlux_wind/'

for (k in 1:nrow(sitelist)){

    sitename   = sitelist$sitename[k]
    print(sitename)

    nc_file    = nc_open(paste0('https://dap.ozflux.org.au/thredds/dodsC/ozflux/sites/',sitename,'/L4/default/',sitename,'_L4.nc'))
    wind_time  = ncvar_get(nc_file, 'time')
    
    TZ         = sitelist$standard_timezone[k]
    local_time = ISOdatetime(1800,1,1,0,0,0,tz=TZ) + seconds(wind_time*3600*24)

    # create dataframe to store the data
    df_wind    = data.frame('local_time' = format(local_time, '%Y-%m-%d %H:%M:%S'))

    # filter out the varnames starting with 'Wd' or 'Ws'
    wind_idx   = which(substr(names(nc_file$var), 1, 2) == 'Wd' | substr(names(nc_file$var), 1, 2) == 'Ws')

    for (j in 1:length(wind_idx)){

        varname = names(nc_file$var)[wind_idx[j]]
        print(varname)

        # read the data
        wind_data = ncvar_get(nc_file, varname)

        # store the data in the dataframe
        df_wind[varname] = wind_data
    }
    
    # filter out the varnames starting with 'Fs'
    fs_idx     = which(substr(names(nc_file$var), 1, 2) == 'Fs')

    for (j in 1:length(fs_idx)){

        varname = names(nc_file$var)[fs_idx[j]]
        print(varname)

        # read the data
        wind_data = ncvar_get(nc_file, varname)

        # store the data in the dataframe
        df_wind[varname] = wind_data
    }

    write.table(df_wind, paste0(out_path, sitename, '_wind.csv'), row.names=FALSE, quote=FALSE, sep=',')
}
