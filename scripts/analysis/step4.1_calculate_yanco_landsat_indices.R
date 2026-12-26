#!/usr/bin/env Rscript
# Script: step4.1_calculate_yanco_landsat_indices.R
# Objective: Calculate clear-day condition indices at 100 m over the Yanco tile from Landsat LST and NDVI and upscaled soil moisture.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-11-17
# Inputs: Site table; monthly 2.5th and 97.5th percentile rasters of LST, NDVI and upscaled soil moisture; cloud-masked Landsat LST and NDVI; daily 100 m upscaled soil moisture.
# Outputs: <store>/4_Yanco_validation/ci_raw/{rsmci_upscaled,rtci_landsat,vci_landsat}/ daily GeoTIFFs, 2016 to 2021.
# Usage: Rscript scripts/analysis/step4.1_calculate_yanco_landsat_indices.R
# Dependencies: R packages terra, stringr, foreach, doParallel

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

library(terra)
library(stringr)
library(foreach)
library(doParallel)

# Process the days in parallel.
cl <- makeCluster(12)
registerDoParallel(cl)

# Site table.
site_df <- read.csv("/datasets/work/d61-af-soilmoisture/work/agri_drought/0_code/0_study_sites.csv")

# Percentile bounds, Landsat scenes, upscaled soil moisture and output folders.
path2cond_aus  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/aus/"
path2cond_local <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/local/"
path2cond_sm   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/1_cond_index_cap/ci/local/Yanco/sm_upscaled/"

path2lst_lan   <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_lst_masked/"
path2ndvi_lan  <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/gadi_data/1_landsat_ndvi_masked/"
path2sm_up     <- "/datasets/work/d61-af-soilmoisture/work/model_averaging/4_upscaled_sm/100m/global/rf/"

out_path       <- "/datasets/work/d61-af-soilmoisture/work/agri_drought/4_Yanco_validation/ci_raw/"

# Site 12 is Yanco.
i <- 12

sitename <- site_df$sitename[i]
print(paste0("Processing site: ", sitename))

DOI <- seq(as.Date("2016-01-01"), as.Date("2021-12-31"), by = "day")

# An empty 100 m grid of the tile.
roi_100m <- rast(ext(site_df$xmn[i], site_df$xmx[i], site_df$ymn[i], site_df$ymx[i]), res = 0.001, crs = "EPSG:4326")
roi_100m[] <- NA

# Indices of one day, each held within 0.025 to 0.975. Soil moisture is reversed so that high values
# mean dry soil.
foreach (k = seq_along(DOI), .packages = c("terra")) %dopar% {

  month_str <- format(DOI[k], "%m")

  lst_max  <- rast(paste0(path2cond_local, sitename, "/lst/lst_2016-2023_", month_str, "_max_0.975.tif"))
  lst_min  <- rast(paste0(path2cond_local, sitename, "/lst/lst_2016-2023_", month_str, "_min_0.025.tif"))
  ndvi_max <- rast(paste0(path2cond_local, sitename, "/ndvi/ndvi_2016-2023_", month_str, "_max_0.975.tif"))
  ndvi_min <- rast(paste0(path2cond_local, sitename, "/ndvi/ndvi_2016-2023_", month_str, "_min_0.025.tif"))
  sm_max   <- rast(paste0(path2cond_sm, "sm_2016-2021_", month_str, "_max_0.975.tif"))
  sm_min   <- rast(paste0(path2cond_sm, "sm_2016-2021_", month_str, "_min_0.025.tif"))

  lst_file <- list.files(paste0(path2lst_lan, sitename), pattern = format(DOI[k], "%Y%m%d"), full.names = TRUE)
  ndvi_file <- list.files(paste0(path2ndvi_lan, sitename), pattern = format(DOI[k], "%Y%m%d"), full.names = TRUE)
  sm_file  <- paste0(path2sm_up, format(DOI[k], "Upscaled_SM_rf_daily_100m_%Y%m%d.tif"))

  # With a Landsat scene, all three indices are written.
  if (length(lst_file) > 0) { # check if lst_file exists

    sm       <- rast(sm_file)
    rsmci    <- (sm_max - sm) / (sm_max - sm_min)
    rsmci[rsmci > 0.975] <- 0.975
    rsmci[rsmci < 0.025] <- 0.025
    writeRaster(rsmci, paste0(out_path, "rsmci_upscaled/rSMCI_100m_", format(DOI[k], "%Y%m%d"), ".tif"), overwrite = TRUE)

    lst      <- rast(lst_file)
    rtci     <- (lst - lst_min) / (lst_max - lst_min)
    rtci[rtci > 0.975] <- 0.975
    rtci[rtci < 0.025] <- 0.025
    writeRaster(rtci, paste0(out_path, "rtci_landsat/rTCI_Landsat_100m_", format(DOI[k], "%Y%m%d"), ".tif"), overwrite = TRUE)

    ndvi     <- rast(ndvi_file)
    vci      <- (ndvi - ndvi_min) / (ndvi_max - ndvi_min)
    vci[vci > 0.975] <- 0.975
    vci[vci < 0.025] <- 0.025
    writeRaster(vci, paste0(out_path, "vci_landsat/VCI_Landsat_100m_", format(DOI[k], "%Y%m%d"), ".tif"), overwrite = TRUE)

  # Without one, only the soil moisture index is written.
  } else if (file.exists(sm_file)) {

    print(paste0("Some files not found"))

    sm       <- rast(sm_file)
    rsmci    <- (sm_max - sm) / (sm_max - sm_min)
    rsmci[rsmci > 0.975] <- 0.975
    rsmci[rsmci < 0.025] <- 0.025
    writeRaster(rsmci, paste0(out_path, "rsmci_upscaled/rSMCI_100m_", format(DOI[k], "%Y%m%d"), ".tif"), overwrite = TRUE)
  }
}
