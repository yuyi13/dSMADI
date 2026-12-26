#!/usr/bin/env Rscript
# Script: step2.3_calculate_spatial_variability.R
# Objective: Calculate, for each tower tile, the median climatology of weekly dSMADI and ECOSTRESS ESI on their common dates and the spatial standard deviation of each climatology within a moving window of 101 x 101 pixels, about 10 km.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-03-25
# Last updated: 2026-12-25
# Inputs: Weekly dSMADI <store>/4_smadi_local_logScaling/S-GRAFS/weekly/ubestarfm/<sitename>/; weekly ESI <store>/7_esi_local/weekly/<sitename>/ (step 2.2); site table ancillary/study_sites.csv.
# Outputs: <store>/5_spatial_stats/spatial_var_local/<sitename>/ climatology and spatial standard deviation GeoTIFFs.
# Usage: Rscript scripts/analysis/step2.3_calculate_spatial_variability.R
# Dependencies: R packages terra, ncdf4, parallel

# Reference only: the paths below point to internal project storage, where this step of the
# dSMADI study was run, so the script does not run elsewhere as written.

# The script works on single-layer climatologies: no statistic is produced for individual dates. All
# rasters are assumed to share one grid. The standard deviation is used in place of the coefficient
# of variation, so the two indices do not need to be given the same direction of stress.
suppressPackageStartupMessages({
  library(ncdf4)
  library(terra)
})

# Site table of this repository, found from the place of this script. R writes a space in the path
# of the script as ~+~.
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
sites_csv   <- file.path(dirname(script_file), "..", "..", "ancillary", "study_sites.csv")

# Settings: input and output folders (one subfolder per site), years of the climatology,
# the share of valid pixels that an ESI map needs, the moving window and the number of cores.
smadi_base_dir <- "/g/data/ym05/agri_drought/4_smadi_local_logScaling/S-GRAFS/weekly/ubestarfm"
esi_base_dir   <- "/g/data/ym05/agri_drought/7_esi_local/weekly"
out_base_dir   <- "/g/data/ym05/agri_drought/5_spatial_stats/spatial_var_local"

years <- c(2016, 2023)   # inclusive filter for climatology window
min_valid_percent <- 66   # % non-NA required for an ESI raster to be "valid"
window_pix <- c(101L, 101L)  # about 10 x 10 km at 100 m per pixel; must be odd x odd
default_cores <- parallel::detectCores(logical = FALSE)
if (is.na(default_cores)) {
  default_cores <- 1L
}
default_cores <- max(1L, default_cores - 1L)
n_cores <- max(1L, as.integer(Sys.getenv("N_CORES", unset = default_cores)))

# Date from the eight-digit stamp in a file name.
extract_date <- function(filename) {
  token <- regmatches(filename, regexpr("\\d{8}", filename))
  if (length(token) == 0) {
    return(NA)
  }
  as.Date(token, "%Y%m%d")
}

# Share of pixels with data.
percent_non_na <- function(r) {
  total <- ncell(r)
  if (is.na(total) || total == 0) {
    return(0)
  }
  valid <- global(!is.na(r), "sum", na.rm = TRUE)[1, 1]
  100 * (valid / total)
}

# Whether an ESI map has enough valid pixels to be used.
check_esi_validity <- function(path, min_valid_percent) {
  r <- rast(path)
  p <- percent_non_na(r)
  list(valid = (p >= min_valid_percent), valid_percent = p)
}

# A moving window needs a central pixel, hence odd dimensions.
ensure_odd_window <- function(win) {
  if (length(win) != 2L) {
    stop("window_pix must be length-2 (rows, cols).")
  }
  if (win[1] %% 2L == 0L || win[2] %% 2L == 0L) {
    stop("window_pix must be odd x odd (e.g., 101 x 101).")
  }
  invisible(TRUE)
}

# Climatology: median of each pixel through time.
median_composite <- function(r_stack) {
  app(r_stack, fun = quantile, probs = 0.5, na.rm = TRUE)
}

# Standard deviation within the moving window of a single-layer map; missing where the window holds
# fewer than two values.
compute_kernel_sd <- function(r, win_pix = c(101L, 101L)) {
  stopifnot(inherits(r, "SpatRaster"), nlyr(r) == 1L)
  ensure_odd_window(win_pix)
  w <- matrix(1, nrow = win_pix[1], ncol = win_pix[2])

  s <- focal(r, w = w, fun = sd,    na.rm = TRUE, na.policy = "omit",
    pad = TRUE, fill = NA)
  cnt <- focal(!is.na(r), w = w, fun = sum, na.rm = TRUE,
    na.policy = "omit", pad = TRUE, fill = 0)

  s[cnt < 2] <- NA
  names(s) <- "sd"
  s
}

# Climatologies and their spatial standard deviation for one site.
process_site <- function(site_row,
    smadi_base_dir,
    esi_base_dir,
    out_base_dir,
    min_valid_percent,
    window_pix,
    years) {
  # The site name column may be called site, sitename or name.
  cn <- tolower(colnames(site_row))
  site_col <- if ("site" %in% cn) {
    colnames(site_row)[which(cn == "site")[1]]
  } else if ("sitename" %in% cn) {
    colnames(site_row)[which(cn == "sitename")[1]]
  } else if ("name" %in% cn) {
    colnames(site_row)[which(cn == "name")[1]]
  } else {
    NULL
  }
  sitename <- if (!is.null(site_col)) {
    as.character(site_row[[site_col]])
  } else {
    "site"
  }
  message(sprintf("== Site: %s ==", sitename))

  smadi_dir <- file.path(smadi_base_dir, sitename)
  esi_dir   <- file.path(esi_base_dir,   sitename)
  out_dir   <- file.path(out_base_dir,   sitename)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  if (!dir.exists(smadi_dir)) {
    warning(sprintf("[%s] SMADI dir not found: %s", sitename, smadi_dir))
    return(invisible(NULL))
  }
  if (!dir.exists(esi_dir)) {
    warning(sprintf("[%s] ESI dir not found: %s", sitename, esi_dir))
    return(invisible(NULL))
  }

  # List the maps and their dates.
  smadi_files <- list.files(smadi_dir, pattern = "\\.(tif|nc)$", full.names = TRUE)
  esi_files   <- list.files(esi_dir,   pattern = "\\.(tif|nc)$", full.names = TRUE)
  if (length(smadi_files) == 0 || length(esi_files) == 0) {
    warning(sprintf("[%s] No input files found.", sitename))
    return(invisible(NULL))
  }

  smadi_dates <- extract_date(basename(smadi_files))
  esi_dates   <- extract_date(basename(esi_files))

  # Keep the years of the climatology.
  if (!is.null(years) && length(years) == 2) {
    dmin <- as.Date(sprintf("%d-01-01", years[1]))
    dmax <- as.Date(sprintf("%d-12-31", years[2]))
    keep_s <- which(!is.na(smadi_dates) & smadi_dates >= dmin & smadi_dates <= dmax)
    keep_e <- which(!is.na(esi_dates)   & esi_dates   >= dmin & esi_dates   <= dmax)
    smadi_files <- smadi_files[keep_s]
    smadi_dates <- smadi_dates[keep_s]
    esi_files   <- esi_files[keep_e]
    esi_dates   <- esi_dates[keep_e]
  }

  # Screen the ESI maps before the dates are matched.
  message(sprintf("[%s] Screening ESI validity (>= %d%% non-NA)...",
    sitename, min_valid_percent))
  if (length(esi_files) == 0) {
    warning(sprintf("[%s] No ESI files after year filter.", sitename))
    return(invisible(NULL))
  }
  val_mask <- logical(length(esi_files))
  for (i in seq_along(esi_files)) {
    res <- check_esi_validity(esi_files[i], min_valid_percent)
    val_mask[i] <- isTRUE(res$valid)
  }
  esi_files_valid <- esi_files[val_mask]
  esi_dates_valid <- esi_dates[val_mask]

  if (length(esi_files_valid) == 0) {
    warning(sprintf("[%s] No valid ESI files after validity screening.", sitename))
    return(invisible(NULL))
  }

  # Both climatologies use the dates common to dSMADI and the accepted ESI maps.
  common_dates <- as.Date(sort(intersect(smadi_dates, esi_dates_valid)))
  if (length(common_dates) == 0) {
    warning(sprintf("[%s] No common dates between SMADI and valid ESI.", sitename))
    return(invisible(NULL))
  }
  message(sprintf("[%s] Common dates for climatology: %d", sitename, length(common_dates)))

  # Files of the common dates, in time order.
  idx_s <- which(smadi_dates %in% common_dates)
  idx_e <- which(esi_dates_valid %in% common_dates)
  ord_s <- order(smadi_dates[idx_s])
  ord_e <- order(esi_dates_valid[idx_e])

  smadi_subset <- smadi_files[idx_s][ord_s]
  esi_subset   <- esi_files_valid[idx_e][ord_e]

  # Read the two stacks.
  r_smadi <- rast(smadi_subset)
  r_esi   <- rast(esi_subset)

  # Median climatology of each index.
  smadi_clim <- median_composite(r_smadi)
  names(smadi_clim) <- "dSMADI_climatology_median"

  esi_clim   <- median_composite(r_esi)
  names(esi_clim) <- "ESI_climatology_median"

  writeRaster(smadi_clim, file.path(out_dir, "dSMADI_climatology_median.tif"), overwrite = TRUE)
  writeRaster(esi_clim,   file.path(out_dir, "ESI_climatology_median.tif"),    overwrite = TRUE)

  # Spatial standard deviation of each climatology.
  sd_smadi <- compute_kernel_sd(smadi_clim, win_pix = window_pix)
  sd_esi   <- compute_kernel_sd(esi_clim,   win_pix = window_pix)
  names(sd_smadi) <- sprintf("dSMADI_clim_SD_%dx%d", window_pix[1], window_pix[2])
  names(sd_esi)   <- sprintf("ESI_clim_SD_%dx%d",    window_pix[1], window_pix[2])

  writeRaster(sd_smadi, file.path(out_dir, paste0(names(sd_smadi), ".tif")), overwrite = TRUE)
  writeRaster(sd_esi,   file.path(out_dir, paste0(names(sd_esi),   ".tif")), overwrite = TRUE)

  invisible(list(site = sitename,
    n_common_dates = length(common_dates),
    out_dir = out_dir))
}

# Run every site of the table, in parallel where more than one core is available. A site that fails
# is reported and skipped.
run_all_sites <- function(n_cores = NULL) {
  if (!file.exists(sites_csv)) {
    stop(sprintf("Sites CSV not found: %s", sites_csv))
  }
  sites <- read.csv(sites_csv, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(sites) == 0) {
    stop("Sites CSV is empty.")
  }

  cn <- tolower(colnames(sites))
  site_col <- if ("site" %in% cn) {
    colnames(sites)[which(cn == "site")[1]]
  } else if ("sitename" %in% cn) {
    colnames(sites)[which(cn == "sitename")[1]]
  } else if ("name" %in% cn) {
    colnames(sites)[which(cn == "name")[1]]
  } else {
    NULL
  }

  n_cores_in <- if (is.null(n_cores)) {
    get("n_cores", inherits = TRUE)
  } else {
    n_cores
  }
  n_cores_use <- max(1L, min(as.integer(n_cores_in), nrow(sites)))
  message(sprintf("Running %d sites with %d core(s).", nrow(sites), n_cores_use))

  run_one_site <- function(i) {
    sitename <- if (!is.null(site_col)) {
      as.character(sites[i, site_col, drop = TRUE])
    } else {
      sprintf("site_%d", i)
    }
    message(sprintf("\n[%d/%d] Running site: %s", i, nrow(sites), sitename))
    tryCatch(
      process_site(
        site_row = sites[i, , drop = FALSE],
        smadi_base_dir = smadi_base_dir,
        esi_base_dir = esi_base_dir,
        out_base_dir = out_base_dir,
        min_valid_percent = min_valid_percent,
        window_pix = window_pix,
        years = years
      ),
      error = function(e) {
        warning(sprintf("Site %d failed: %s", i, e$message))
        NULL
      }
    )
  }

  if (n_cores_use <= 1L) {
    results <- lapply(seq_len(nrow(sites)), run_one_site)
  } else {
    results <- parallel::mclapply(seq_len(nrow(sites)), run_one_site, mc.cores = n_cores_use)
  }
  invisible(results)
}

# Run the calculation.
run_all_sites()
