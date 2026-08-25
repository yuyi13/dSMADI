#!/usr/bin/env Rscript
# Script: 7_spatial_variability_v3.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 7_spatial_variability_v3.R.
# Author: Yi Yu
# Created: 2026-03-25
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/7_spatial_variability_v3.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   Spatial SD on climatology (median composite) for dSMADI & ESI
# author:      Yi Yu (yi.yu.phd@gmail.com)
# last update: 2026-01-27
##################################################################
# Notes:
# 1) We first compute per-variable climatology (median over valid dates),
#    then compute a kernel-based (moving-window) spatial SD on that single-layer
#    climatology. No per-date variability is produced here.
# 2) ESI files are filtered by a valid-pixel threshold BEFORE dates are intersected.
# 3) Site-specific input dirs are constructed as <base_dir>/<sitename>.
# 4) All rasters are assumed pre-aligned (same CRS/resolution/extent).
# 5) Because we use SD (not CV), polarity transforms like 1 - ESI are unnecessary.
##################################################################

suppressPackageStartupMessages({
    library(ncdf4)
    library(terra)
})

# ----------------------------- CONFIG ---------------------------------
smadi_base_dir = "/g/data/ym05/agri_drought/4_smadi_local_logScaling/S-GRAFS/weekly/ubestarfm"
esi_base_dir   = "/g/data/ym05/agri_drought/7_esi_local/weekly"
out_base_dir   = "/g/data/ym05/agri_drought/5_spatial_stats/spatial_var_local"
sites_csv      = "/g/data/ym05/github/yuyi13/dSMADI/0_ancillary/au/0_study_sites.csv"

years = c(2016, 2023)   # inclusive filter for climatology window
min_valid_percent = 66   # % non-NA required for an ESI raster to be "valid"
window_pix = c(11L, 11L)  # ~10x10 km at 100 m/px; must be odd × odd
default_cores = parallel::detectCores(logical = FALSE)
if (is.na(default_cores)) default_cores = 1L
default_cores = max(1L, default_cores - 1L)
n_cores = max(1L, as.integer(Sys.getenv("N_CORES", unset = default_cores)))
# ----------------------------------------------------------------------

# ------------------------------ HELPERS --------------------------------
extract_date = function(filename) {
    token = regmatches(filename, regexpr("\\d{8}", filename))
    if (length(token) == 0) return(NA)
    as.Date(token, "%Y%m%d")
}

percent_non_na = function(r) {
    total = ncell(r)
    if (is.na(total) || total == 0) return(0)
    valid = global(!is.na(r), "sum", na.rm = TRUE)[1, 1]
    100 * (valid / total)
}

check_esi_validity = function(path, min_valid_percent) {
    r = rast(path)
    p = percent_non_na(r)
    list(valid = (p >= min_valid_percent), valid_percent = p)
}

ensure_odd_window = function(win) {
    if (length(win) != 2L) stop("window_pix must be length-2 (rows, cols).")
    if (win[1] %% 2L == 0L || win[2] %% 2L == 0L) {
        stop("window_pix must be odd x odd (e.g., 101 x 101).")
    }
    invisible(TRUE)
}

# Climatology (median composite across time)
median_composite = function(r_stack) {
    app(r_stack, fun = quantile, probs=0.5, na.rm = TRUE)
}

# Kernel-based spatial SD on a single-layer raster
# SD within the window; NA where count < 2
compute_kernel_sd = function(r, win_pix = c(101L, 101L)) {
    stopifnot(inherits(r, "SpatRaster"), nlyr(r) == 1L)
    ensure_odd_window(win_pix)
    w = matrix(1, nrow = win_pix[1], ncol = win_pix[2])

    s = focal(r, w = w, fun = sd,    na.rm = TRUE, na.policy = "omit",
              pad = TRUE, fill = NA)
    cnt = focal(!is.na(r), w = w, fun = sum, na.rm = TRUE,
                na.policy = "omit", pad = TRUE, fill = 0)

    s[cnt < 2] = NA
    names(s) = "sd"
    s
}

# ------------------------- PER-SITE PROCESSING -------------------------
process_site = function(site_row,
                        smadi_base_dir,
                        esi_base_dir,
                        out_base_dir,
                        min_valid_percent,
                        window_pix,
                        years) {

    # Accept common column names for site
    cn = tolower(colnames(site_row))
    site_col = if ("site" %in% cn) colnames(site_row)[which(cn == "site")[1]] else
               if ("sitename" %in% cn) colnames(site_row)[which(cn == "sitename")[1]] else
               if ("name" %in% cn) colnames(site_row)[which(cn == "name")[1]] else NULL
    sitename = if (!is.null(site_col)) as.character(site_row[[site_col]]) else "site"
    message(sprintf("== Site: %s ==", sitename))

    smadi_dir = file.path(smadi_base_dir, sitename)
    esi_dir   = file.path(esi_base_dir,   sitename)
    out_dir   = file.path(out_base_dir,   sitename)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    if (!dir.exists(smadi_dir)) {
        warning(sprintf("[%s] SMADI dir not found: %s", sitename, smadi_dir))
        return(invisible(NULL))
    }
    if (!dir.exists(esi_dir)) {
        warning(sprintf("[%s] ESI dir not found: %s", sitename, esi_dir))
        return(invisible(NULL))
    }

    smadi_files = list.files(smadi_dir, pattern = "\\.(tif|nc)$", full.names = TRUE)
    esi_files   = list.files(esi_dir,   pattern = "\\.(tif|nc)$", full.names = TRUE)
    if (length(smadi_files) == 0 || length(esi_files) == 0) {
        warning(sprintf("[%s] No input files found.", sitename))
        return(invisible(NULL))
    }

    smadi_dates = extract_date(basename(smadi_files))
    esi_dates   = extract_date(basename(esi_files))

    # Filter by climatology years
    if (!is.null(years) && length(years) == 2) {
        dmin = as.Date(sprintf("%d-01-01", years[1]))
        dmax = as.Date(sprintf("%d-12-31", years[2]))
        keep_s = which(!is.na(smadi_dates) & smadi_dates >= dmin & smadi_dates <= dmax)
        keep_e = which(!is.na(esi_dates)   & esi_dates   >= dmin & esi_dates   <= dmax)
        smadi_files = smadi_files[keep_s]; smadi_dates = smadi_dates[keep_s]
        esi_files   = esi_files[keep_e];   esi_dates   = esi_dates[keep_e]
    }

    # ESI validity screening (keep only files with sufficient non-NA pixels)
    message(sprintf("[%s] Screening ESI validity (>= %d%% non-NA)...",
                    sitename, min_valid_percent))
    if (length(esi_files) == 0) {
        warning(sprintf("[%s] No ESI files after year filter.", sitename))
        return(invisible(NULL))
    }
    val_mask = logical(length(esi_files))
    for (i in seq_along(esi_files)) {
        res = check_esi_validity(esi_files[i], min_valid_percent)
        val_mask[i] = isTRUE(res$valid)
    }
    esi_files_valid = esi_files[val_mask]
    esi_dates_valid = esi_dates[val_mask]

    if (length(esi_files_valid) == 0) {
        warning(sprintf("[%s] No valid ESI files after validity screening.", sitename))
        return(invisible(NULL))
    }

    # Use only dates common to SMADI and valid ESI so both climatologies share the same dates
    common_dates = as.Date(sort(intersect(smadi_dates, esi_dates_valid)))
    if (length(common_dates) == 0) {
        warning(sprintf("[%s] No common dates between SMADI and valid ESI.", sitename))
        return(invisible(NULL))
    }
    message(sprintf("[%s] Common dates for climatology: %d", sitename, length(common_dates)))

    # Subset file lists to the common dates (preserve chronological order)
    idx_s = which(smadi_dates %in% common_dates)
    idx_e = which(esi_dates_valid %in% common_dates)
    ord_s = order(smadi_dates[idx_s])
    ord_e = order(esi_dates_valid[idx_e])

    smadi_subset = smadi_files[idx_s][ord_s]
    esi_subset   = esi_files_valid[idx_e][ord_e]

    # Load stacks
    r_smadi = rast(smadi_subset)
    r_esi   = rast(esi_subset)

    # 1) Climatology (median composite)
    smadi_clim = median_composite(r_smadi)
    names(smadi_clim) = "dSMADI_climatology_median"
    
    esi_clim   = median_composite(r_esi)
    names(esi_clim) = "ESI_climatology_median"

    writeRaster(smadi_clim, file.path(out_dir, "dSMADI_climatology_median.tif"), overwrite = TRUE)
    writeRaster(esi_clim,   file.path(out_dir, "ESI_climatology_median.tif"),    overwrite = TRUE)

    # 2) Spatial SD on the climatology
    sd_smadi = compute_kernel_sd(smadi_clim, win_pix = window_pix)
    sd_esi   = compute_kernel_sd(esi_clim,   win_pix = window_pix)
    names(sd_smadi) = sprintf("dSMADI_clim_SD_%dx%d", window_pix[1], window_pix[2])
    names(sd_esi)   = sprintf("ESI_clim_SD_%dx%d",    window_pix[1], window_pix[2])

    writeRaster(sd_smadi, file.path(out_dir, paste0(names(sd_smadi), ".tif")), overwrite = TRUE)
    writeRaster(sd_esi,   file.path(out_dir, paste0(names(sd_esi),   ".tif")), overwrite = TRUE)

    invisible(list(site = sitename,
                   n_common_dates = length(common_dates),
                   out_dir = out_dir))
}

# ------------------------------- DRIVER --------------------------------
run_all_sites = function(n_cores = NULL) {
    if (!file.exists(sites_csv)) stop(sprintf("Sites CSV not found: %s", sites_csv))
    sites = read.csv(sites_csv, stringsAsFactors = FALSE, check.names = FALSE)
    if (nrow(sites) == 0) stop("Sites CSV is empty.")

    cn = tolower(colnames(sites))
    site_col = if ("site" %in% cn) colnames(sites)[which(cn == "site")[1]] else
               if ("sitename" %in% cn) colnames(sites)[which(cn == "sitename")[1]] else
               if ("name" %in% cn) colnames(sites)[which(cn == "name")[1]] else NULL

    n_cores_in = if (is.null(n_cores)) get("n_cores", inherits = TRUE) else n_cores
    n_cores_use = max(1L, min(as.integer(n_cores_in), nrow(sites)))
    message(sprintf("Running %d sites with %d core(s).", nrow(sites), n_cores_use))

    run_one_site = function(i) {
        sitename = if (!is.null(site_col)) as.character(sites[i, site_col, drop = TRUE]) else sprintf("site_%d", i)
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
        results = lapply(seq_len(nrow(sites)), run_one_site)
    } else {
        results = parallel::mclapply(seq_len(nrow(sites)), run_one_site, mc.cores = n_cores_use)
    }
    invisible(results)
}

# Uncomment to run:
run_all_sites()
