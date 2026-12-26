#!/usr/bin/env Rscript
# Script: step1.5_fill_landsat_gaps.R
# Objective: Fill the cloud gaps of the masked Landsat LST and NDVI scenes by linear interpolation between neighbouring scenes.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-08-01
# Inputs: Masked Landsat LST (step 1.2) and NDVI (step 1.4).
# Outputs: <store>/1_landsat_lst_interp/<site>/ and <store>/1_landsat_ndvi_interp/<site>/
# Usage: Rscript pipeline/australia/step1.5_fill_landsat_gaps.R
# Dependencies: R packages ImageFusion, stringr

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(ImageFusion)
library(stringr)

# The site table gives the names of the 12 tiles.
site_df <- read.csv("/g/data/os22/users/yu/agri_drought/0_code/0_study_sites.csv")

for (k in 1:12) {
  print(paste0("processing the site ", k, " for ", site_df$sitename[k]))

  # Input and output folders of the LST and the NDVI.
  landsat_lst <- paste0("/g/data/os22/users/yu/agri_drought/1_landsat_lst_masked/", site_df$sitename[k], "/")
  lst_interp  <- paste0("/g/data/os22/users/yu/agri_drought/1_landsat_lst_interp/", site_df$sitename[k], "/")

  landsat_ndvi <- paste0("/g/data/os22/users/yu/agri_drought/1_landsat_ndvi_masked/", site_df$sitename[k], "/")
  ndvi_interp  <- paste0("/g/data/os22/users/yu/agri_drought/1_landsat_ndvi_interp/", site_df$sitename[k], "/")

  if (!dir.exists(lst_interp)) {
    dir.create(lst_interp, recursive = TRUE)
  }
  if (!dir.exists(ndvi_interp)) {
    dir.create(ndvi_interp, recursive = TRUE)
  }

  # Order the scenes of both satellites by date.
  landsat_lst_fl <- list.files(landsat_lst, pattern = "Landsat", full.names = TRUE)
  landsat_lst_fl <- landsat_lst_fl[order(as.Date(str_sub(landsat_lst_fl, -12, -5), "%Y%m%d"))]

  # Interpolate linearly between the clear values before and after a gap. The scenes are numbered in
  # order, so the limit of 3 counts scenes and not days. Values of 250 K or less count as missing.
  imginterp_task(filenames = landsat_lst_fl,
    dates = seq_along(landsat_lst_fl), limit_days = 3,
    invalid_ranges = "[-inf,250]",
    out_prefix = lst_interp)

  # The names of the filled scenes no longer distinguish the two satellites.
  output_lst_fl  <- list.files(lst_interp, pattern = "Landsat", full.names = TRUE)
  lst_fl_newname <- str_remove_all(output_lst_fl, "-8")
  lst_fl_newname <- str_remove_all(lst_fl_newname, "-9")
  lst_fl_newname <- str_replace_all(lst_fl_newname, "cloudrm_", "interp_")
  file.rename(output_lst_fl, lst_fl_newname)

  # The same for the NDVI, where values of -1 or less count as missing.
  landsat_ndvi_fl <- list.files(landsat_ndvi, pattern = "Landsat", full.names = TRUE)
  landsat_ndvi_fl <- landsat_ndvi_fl[order(as.Date(str_sub(landsat_ndvi_fl, -12, -5), "%Y%m%d"))]

  imginterp_task(filenames = landsat_ndvi_fl,
    dates = seq_along(landsat_ndvi_fl), limit_days = 3,
    invalid_ranges = "[-inf,-1]",
    out_prefix = ndvi_interp)

  output_ndvi_fl  <- list.files(ndvi_interp, pattern = "Landsat", full.names = TRUE)
  ndvi_fl_newname <- str_remove_all(output_ndvi_fl, "-8")
  ndvi_fl_newname <- str_remove_all(ndvi_fl_newname, "-9")
  ndvi_fl_newname <- str_replace_all(ndvi_fl_newname, "cloudrm_", "interp_")
  file.rename(output_ndvi_fl, ndvi_fl_newname)
}
