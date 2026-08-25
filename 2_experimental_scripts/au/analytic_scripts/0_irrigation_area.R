#!/usr/bin/env Rscript
# Script: 0_irrigation_area.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 0_irrigation_area.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/0_irrigation_area.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   irrigation area 
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2024-06-10
# no runable code here, just for reference
##################################################################

source('/g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/functions/function_SetupForGraphics.R')
library(terra)

irri_vec = vect('/datasets/work/d61-af-soilmoisture/work/agri_drought/irrigation_area/aus_irrigation_area_vec/irrv1ac.shp')
irri_rst = rast(irri_shp, res=0.01, crs=PROJ_LATLON)

irri_vec_sub = crop(irri_vec, rast(ext(146,147,-35.3,-34.3), crs=PROJ_LATLON))


irri_fao_rst = rast('/datasets/work/d61-af-soilmoisture/work/agri_drought/irrigation_area/gmia_v5_aei_pct.asc')
plot(irri_fao_rst, ext=c(146,147,-35.3,-34.3))

irri_fao_rst[irri_fao_rst > 0] = 1
