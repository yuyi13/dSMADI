#!/usr/bin/env Rscript
# Script: step1.3_add_landsat_acquisition_time.R
# Objective: Copy the masked Landsat LST scenes to files whose names carry the UTC acquisition time.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-08-01
# Inputs: Masked scenes of step 1.2; metadata files of the Geoscience Australia Landsat Collection 3 surface reflectance.
# Outputs: <store>/1_landsat_lst_masked_UTCtime/<site>/Landsat-{8,9}_LST_SW_cloudrm_<yyyymmddThhmmss>.tif
# Usage: Rscript pipeline/australia/step1.3_add_landsat_acquisition_time.R
# Dependencies: R packages stringr, yaml, foreach, doParallel

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(stringr)
library(foreach)
library(doParallel)

# The site table gives the name, extent and Landsat path and row of the 12 tiles.
site_df <- read.csv("/g/data/os22/users/yu/agri_drought/0_code/0_study_sites.csv")

# One worker per tile.
cl <- makeCluster(12)
registerDoParallel(cl)

foreach (k = 1:12, .combine = cbind, .packages = c("stringr", "yaml")) %dopar% {
  print(site_df$sitename[k])

  path2lst   <- paste0("/g/data/os22/users/yu/agri_drought/1_landsat_lst_masked/", site_df$sitename[k], "/")

  # The metadata of the analysis-ready Landsat data of Geoscience Australia hold the acquisition
  # time; they are stored by path, row and date.
  path2ga_l8 <- paste("/g/data/xu18/ga/ga_ls8c_ard_3", str_replace(site_df$landsat_tile.s.[k], "_", "/"), sep = "/")
  path2ga_l9 <- paste("/g/data/xu18/ga/ga_ls9c_ard_3", str_replace(site_df$landsat_tile.s.[k], "_", "/"), sep = "/")

  out_lst    <- paste0("/g/data/os22/users/yu/agri_drought/1_landsat_lst_masked_UTCtime/", site_df$sitename[k], "/")

  if (!dir.exists(out_lst)) {
    dir.create(out_lst, recursive = TRUE)
  }

  # The names of the masked scenes hold the satellite and the date.
  fl <- list.files(path2lst, pattern = "Landsat-8|Landsat-9")
  yyyy <- str_sub(fl, -12, -9)
  mm   <- str_sub(fl, -8, -7)
  dd   <- str_sub(fl, -6, -5)

  for (i in seq_along(fl)) {
    print(fl[i])

    # Find the metadata of the same satellite and date.
    if (substr(fl[i], 1, 9) == "Landsat-8") {
      path2metadata <- paste(path2ga_l8, yyyy[i], mm[i], dd[i], sep = "/")
      outname_prefix <- "Landsat-8_LST_SW_cloudrm_"
    } else {
      path2metadata <- paste(path2ga_l9, yyyy[i], mm[i], dd[i], sep = "/")
      outname_prefix <- "Landsat-9_LST_SW_cloudrm_"
    }

    metadata_file <- list.files(path2metadata, pattern = "odc-metadata.yaml", full.names = TRUE)
    lsat_metadata <- yaml::yaml.load_file(metadata_file)

    # The time is given in UTC. The later steps use it to choose the Himawari image that was taken
    # at the same time.
    acq_time <- as.POSIXct(lsat_metadata$properties$datetime, "%Y-%m-%d %H:%M:%SZ")
    outname <- paste0(outname_prefix, format(acq_time, "%Y%m%dT%H%M%S.tif"))
    file.copy(paste0(path2lst, fl[i]), paste0(out_lst, outname))
  }
}
