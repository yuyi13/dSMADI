#!/usr/bin/env Rscript
# Script: 2_time_series.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 2_time_series.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/2_time_series.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   plot SMADI time series for Yanco
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-05-15
# no runable code here, just for reference
##################################################################

library(ggsci)
SCICOL = pal_nejm('default', alpha=0.7)(5)

tci_val   = extract(tci, cbind(yanco_lon, yanco_lat))
vci_val   = extract(vci, cbind(yanco_lon, yanco_lat))
smci_val  = extract(smci, cbind(yanco_lon, yanco_lat))
smadi_val = extract(smadi, cbind(yanco_lon, yanco_lat))

smadi_ts = read.csv('/datasets/work/d61-af-soilmoisture/work/agri_drought/2_time_series/Yanco_extracted_smadi_data.csv')

plot(as.POSIXct(smadi_ts$time, '%Y%m%d'), smadi_ts$tci, type='p', pch=19, col=SCICOL[1], cex.axis=2, xlab='Time', ylab='TCI')
lines(as.POSIXct(smadi_ts$time, '%Y%m%d'), smadi_ts$vci, type='l', lwd=2, col=SCICOL[2], cex.axis=2, xlab='Time', ylab='VCI')
lines(as.POSIXct(smadi_ts$time, '%Y%m%d'), smadi_ts$smci, type='l', lwd=2, col=SCICOL[3], cex.axis=2, xlab='Time', ylab='SMCI')


plot(as.POSIXct(smadi_ts$time, '%Y%m%d'), smadi_ts$smadi, type='p', pch=19, col=SCICOL[4], cex.axis=2, xlab='Time', ylab='SMADI')
