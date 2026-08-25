#!/usr/bin/env bash
# Script: 0_jobSubmit.sh
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 0_jobSubmit.sh.
# Author: Yi Yu
# Created: 2026-06-20
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: bash 2_experimental_scripts/au/analytic_scripts/0_jobSubmit.sh
# Requirements: Bash and external tools documented in the script body.

#PBS -N USYD_PAHGISL
#PBS -P yx97
#PBS -M yi.yu1@sydney.edu.au
#PBS -q express
#PBS -l jobfs=400GB,ncpus=1,mem=32GB,walltime=04:00:00
#PBS -l storage=gdata/yx97+gdata/ym05+scratch/os22
#PBS -j oe
###PBS <"var1=10","var2='A,B'">
#PBS -m abe

#source /g/data/yx97/users_unikey/yiyu0116/softwares/miniconda3/bin/activate
#conda activate geo_env

cd /g/data/ym05/github/yuyi13/dSMADI/2_experimental_scripts/au/analytic_scripts
#export N_CORES=12
#Rscript 7_spatial_variability_v3.R
Rscript 8_compare_modis_viirs_ndvi.R
