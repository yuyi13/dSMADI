#!/usr/bin/env Rscript
# Script: fig_14_smadi_ts.R
# Objective: Plot SMADI time series against OzFlux SMADI for selected sites.
# Author: Yi Yu (yi.yu.phd@gmail.com)
# Created: 2025-09-04
# Last updated: 2026-08-25
# Inputs: /g/data/ym05/agri_drought/4_smadi_extracted/in_situ/ci/*_ci_in_situ.csv; /g/data/ym05/agri_drought/4_smadi_extracted/in_situ/extracted/*_extracted_data.csv; /g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv
# Outputs: /g/data/ym05/agri_drought/figures/smadi_ts.png; /g/data/ym05/agri_drought/figures/legend.png
# Usage: Rscript /g/data/ym05/github/yuyi13/dSMADI/3_figure_scripts/au/fig_14_smadi_ts.R
# Dependencies: R packages ncdf4, terra, stringr, ggsci, dplyr, lubridate

library(ncdf4)
library(terra)
library(stringr)
library(ggsci)
library(dplyr)
library(lubridate)

SCICOL = pal_nejm('default', alpha=0.6)(4)
plot_tz = 'UTC'

DOI = seq(as.Date('2016-01-01'), as.Date('2023-12-31'), by=7)

path2ci    = '/g/data/ym05/agri_drought/4_smadi_extracted/in_situ/ci/'
path2smadi = '/g/data/ym05/agri_drought/4_smadi_extracted/in_situ/extracted/'

site_df    = read.csv('/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv')

# ********************************************************
# This script was based on the results of 8_in_situ_norm.R
# ********************************************************

png('/g/data/ym05/agri_drought/figures/smadi_ts.png', width=1600, height=900)

m = rbind(1,2,3,4)
layout(m); par(family = "Arial", mar = c(3, 5, 0.5, 5))

for (i in c(2, 6, 10, 12)){

    if (i == 2) i_num = 1
    if (i == 6) i_num = 2
    if (i == 10) i_num = 3
    if (i == 12) i_num = 4

    sitename = site_df$sitename[i]
    siteid   = site_df$siteid[i]
    print(site_df$sitename[i])

    smadi_df = read.csv(paste0(path2smadi, sitename, '_extracted_data.csv'))
    ci_df    = read.csv(paste0(path2ci, sitename, '_ci_in_situ.csv'))

    smadi_in_situ = ci_df$rsmci * ci_df$rtci / c(ci_df$vci_ub[15:length(ci_df$vci_ub)], rep(NA, 14))
    smadi_in_situ_log = log(smadi_in_situ + 1, base = 40)

    smadi_df = cbind(smadi_df[, c('time_utc', 'smadi_5km', 'smadi_100m')], smadi_in_situ_log)

    smadi_df[smadi_df == Inf] = NA
    #smadi_df[is.na(smadi_df$smadi_in_situ_log),] = NA

    # aggregate to weekly
    smadi_df$time_utc = as.POSIXct(smadi_df$time_utc, format = '%Y-%m-%d %H:%M', tz = plot_tz)
    
    weekly_composite  = smadi_df %>%
        # Create a week identifier using floor_date()
        mutate(week = floor_date(time_utc, unit = 'week')) %>%
        # Group by the week
        group_by(week) %>%
        # Calculate the mean for each numeric column
        summarise(
            smadi_5km = median(smadi_5km, na.rm = TRUE),
            smadi_100m = median(smadi_100m, na.rm = TRUE),
            smadi_in_situ_log = median(smadi_in_situ_log, na.rm = TRUE),
            # Include other columns as needed
            .groups = 'drop'
        )

    # Use one shared sample set so both correlations are directly comparable.
    correlation_idx = complete.cases(
        weekly_composite$smadi_5km,
        weekly_composite$smadi_100m,
        weekly_composite$smadi_in_situ_log
    )
    correlation_n = sum(correlation_idx)
    smadi_5km_cor = if (correlation_n > 1) {
        cor(weekly_composite$smadi_5km[correlation_idx], weekly_composite$smadi_in_situ_log[correlation_idx])
    } else {
        NA_real_
    }
    smadi_100m_cor = if (correlation_n > 1) {
        cor(weekly_composite$smadi_100m[correlation_idx], weekly_composite$smadi_in_situ_log[correlation_idx])
    } else {
        NA_real_
    }

    par(mgp = c(0, 2, 0)) # adjust axis label distance

    plot(weekly_composite$week, weekly_composite$smadi_in_situ_log, type='h', col='grey', 
         xlim=c(as.POSIXct('2016-01-01', tz = plot_tz), as.POSIXct('2022-03-31', tz = plot_tz)), xlab='', ylab='',
         ylim=c(0,1), lwd=2.5, cex.axis=2.5)
    
    # Add the highlighting rectangle for Black Summer (Nov 2019 - Feb 2020)
    # Convert dates to POSIXct format for proper plotting
    black_summer_start <- as.POSIXct("2019-11-01", tz = plot_tz)
    black_summer_end <- as.POSIXct("2020-01-31", tz = plot_tz)

    # Add the rectangle before plotting the lines
    rect(xleft = black_summer_start,
         xright = black_summer_end,
         ybottom = 0,
         ytop = 5,  # matches your ylim
         col = rgb(1, 0.8, 0.8, 0.6),  # light red with 60% opacity
         border = NA)  # no border for cleaner look

    # plot smadi 5 km
    lines(weekly_composite$week, weekly_composite$smadi_5km, col=SCICOL[1], lwd=2)
    points(weekly_composite$week, weekly_composite$smadi_5km, col=SCICOL[1], pch=19)
    
    # plot smadi 100 m
    lines(weekly_composite$week, weekly_composite$smadi_100m, col=SCICOL[2], lwd=2)
    points(weekly_composite$week, weekly_composite$smadi_100m, col=SCICOL[2], pch=19)

    legend('topleft', paste0('(', letters[i_num], ') ', site_df$siteid[i]), cex=2.5, bty='n')

    if (i == 2 | i == 6){

        legend(x = as.POSIXct("2016-06-01", tz = plot_tz), y = 1.05,
                legend = c(sprintf("SMADI (5 km): R = %.2f (N = %d)", smadi_5km_cor, correlation_n),
                           sprintf("dSMADI (100 m): R = %.2f (N = %d)", smadi_100m_cor, correlation_n),
                           "OzFlux SMADI"),
                col = c(SCICOL[1:2], "grey"),
                lty = c(1, 1, NA),   # lines for first two, none for square
                pch = c(19, 19, 15), # filled circles for first two, square for OzFlux
                lwd = c(2, 2, NA),
                cex = 2.5,
                bty = "n"
            )
    } else {

        legend('topright', legend = c(sprintf("SMADI (5 km): R = %.2f (N = %d)", smadi_5km_cor, correlation_n),
                                    sprintf("dSMADI (100 m): R = %.2f (N = %d)", smadi_100m_cor, correlation_n),
                                    "OzFlux SMADI"),
                col = c(SCICOL[1:2], "grey"),
                lty = c(1, 1, NA),   # lines for first two, none for square
                pch = c(19, 19, 15), # filled circles for first two, square for OzFlux
                lwd = c(2, 2, NA),
                cex = 2.5,
                bty = "n"
            )
    }
}

dev.off()
