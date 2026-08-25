#!/usr/bin/env Rscript
# Script: 7_cor_spatial_esi_v4.R
# Objective: Preserve the Australian dSMADI paper-processing stage implemented by 7_cor_spatial_esi_v4.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: External dSMADI data paths documented in the script body.
# Outputs: Derived tables, rasters, or figures documented in the script body.
# Usage: Rscript 2_experimental_scripts/au/analytic_scripts/7_cor_spatial_esi_v4.R
# Dependencies: R packages and external tools documented in the script body.

##################################################################
# objective:   Median-climatology spatial correlation (SMADI vs ESI)
#              stratified by land/irrigation classes, across sites
# author:      Yi Yu (yi.yu.phd@gmail.com)  [simplified + CSV sites]
# last update: 2025-09-02
##################################################################

# ---- Libraries ----
library(terra)
library(dplyr)
library(tidyr)
library(tools)

# =========================
# USER CONFIG
# =========================

YEAR_START = 2016
YEAR_END   = 2023
MIN_VALID_PERCENT = 66
MIN_PIXELS = 10
ANALYSIS_CLASSES = c(1, 2, 3)

# Path to the sites CSV (columns: name, smadi_dir, esi_dir, irr_path, out_dir)
SITES_CSV = "/mnt/data/0_study_sites.csv"

# =========================
# HELPERS
# =========================

# Read sites from CSV and normalize columns (case-insensitive).
# Required: name, smadi_dir, esi_dir, irr_path. Optional: out_dir.
read_sites_csv = function(csv_path) {
    if (!file.exists(csv_path)) {
        stop(sprintf("Sites CSV not found: %s", csv_path))
    }
    df = read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE)
    if (nrow(df) == 0) stop("Sites CSV has no rows.")

    # Normalize column names
    cn = tolower(trimws(names(df)))
    names(df) = cn

    required = c("name", "smadi_dir", "esi_dir", "irr_path")
    missing_required = setdiff(required, names(df))
    if (length(missing_required) > 0) {
        stop(sprintf("Sites CSV missing required column(s): %s",
                     paste(missing_required, collapse = ", ")))
    }

    # Ensure out_dir exists or create a default
    if (!("out_dir" %in% names(df))) {
        df$out_dir = NA_character_
    }

    make_default_out = function(smadi_dir, site_name) {
        # Default: parent of SMADI_DIR + "out/<site>"
        base = tryCatch(normalizePath(file.path(smadi_dir, ".."), mustWork = FALSE),
                        error = function(e) file.path(smadi_dir, ".."))
        file.path(base, "out", site_name)
    }

    # Build list of site specs
    sites = lapply(seq_len(nrow(df)), function(i) {
        r = df[i, ]
        site_name = as.character(r$name)
        smadi_dir = as.character(r$smadi_dir)
        esi_dir   = as.character(r$esi_dir)
        irr_path  = as.character(r$irr_path)
        out_dir   = r$out_dir
        if (is.na(out_dir) || !nzchar(out_dir)) {
            out_dir = make_default_out(smadi_dir, site_name)
        }
        list(
            name = site_name,
            SMADI_DIR = smadi_dir,
            ESI_DIR = esi_dir,
            IRR_PATH = irr_path,
            OUT_DIR = out_dir
        )
    })

    sites
}

.extract_date = function(path) {
    b = basename(path)
    s = regmatches(b, regexpr("\\d{8}", b))
    as.Date(s, "%Y%m%d")
}

.doy = function(d) as.integer(format(d, "%j"))

check_esi_validity = function(esi_file, min_valid_percent = 66) {
    r = rast(esi_file)
    total_cells = ncell(r)
    valid_cells = sum(!is.na(values(r, na.rm = FALSE)))
    valid_percent = (valid_cells / total_cells) * 100
    list(
        valid = valid_percent >= min_valid_percent,
        valid_percent = valid_percent,
        total_cells = total_cells,
        valid_cells = valid_cells
    )
}

# Align irrigation map to template grid (EPSG/projection of template).
# Uses nearest-neighbour as requested.
crop_irrig_to_template = function(irrig_path, template_raster) {
    irr_full = rast(irrig_path)
    irr_crop = crop(irr_full, ext(template_raster))
    irr_proj = project(irr_crop, template_raster, method = "near")
    irr_proj
}

# Build per-DOY median climatology using only dates_keep
build_median_climatology = function(files, all_dates, dates_keep, template = NULL) {
    idx = all_dates %in% dates_keep
    files = files[idx]
    dates = all_dates[idx]
    if (length(files) == 0) return(NULL)

    read_and_align = function(f) {
        r = rast(f)
        if (!is.null(template)) {
            r = project(r, template, method = "near")
        }
        r
    }

    df = data.frame(file = files, date = dates, doy = .doy(dates))
    doys = sort(unique(df$doy))

    clim_layers = lapply(doys, function(dy) {
        subf = df$file[df$doy == dy]
        stk = sprc(lapply(subf, read_and_align))
        rr = rast(stk)
        app(rr, median, na.rm = TRUE)
    })

    clim = rast(clim_layers)
    names(clim) = paste0("DOY_", doys)
    clim
}

# Class-wise correlations (absolute Pearson & Spearman) with minimum pixel guard
cor_by_class = function(r1, r2, class_mask, min_pixels = 10) {
    idx = as.logical(values(class_mask))
    v1 = values(r1)[idx]
    v2 = values(r2)[idx]
    ok = !is.na(v1) & !is.na(v2)
    v1 = v1[ok]; v2 = v2[ok]
    if (length(v1) < min_pixels) {
        return(c(
            n_pixels = length(v1),
            abs_pearson = NA_real_,
            p_pearson = NA_real_,
            abs_spearman = NA_real_,
            p_spearman = NA_real_
        ))
    }
    pt = tryCatch(cor.test(v1, v2, method = "pearson"), error = function(e) NULL)
    st = tryCatch(cor.test(v1, v2, method = "spearman"), error = function(e) NULL)
    c(
        n_pixels = length(v1),
        abs_pearson = ifelse(is.null(pt), NA_real_, abs(as.numeric(pt$estimate))),
        p_pearson  = ifelse(is.null(pt), NA_real_, pt$p.value),
        abs_spearman = ifelse(is.null(st), NA_real_, abs(as.numeric(st$estimate))),
        p_spearman  = ifelse(is.null(st), NA_real_, st$p.value)
    )
}

# =========================
# MAIN PER-SITE WORKFLOW
# =========================

process_site = function(site) {
    cat("\n=====================================================\n")
    cat(sprintf("Site: %s\n", site$name))
    cat("=====================================================\n")

    dir.create(site$OUT_DIR, showWarnings = FALSE, recursive = TRUE)

    smadi_files = list.files(site$SMADI_DIR, pattern = "\\.(nc|tif)$", full.names = TRUE)
    esi_files   = list.files(site$ESI_DIR,   pattern = "\\.tif$",     full.names = TRUE)

    if (length(smadi_files) == 0) stop(sprintf("No SMADI files found in: %s", site$SMADI_DIR))
    if (length(esi_files)   == 0) stop(sprintf("No ESI files found in: %s", site$ESI_DIR))

    smadi_dates = .extract_date(smadi_files)
    esi_dates   = .extract_date(esi_files)

    in_range = function(d) d >= as.Date(sprintf("%d-01-01", YEAR_START)) &
                           d <= as.Date(sprintf("%d-12-31", YEAR_END))
    smadi_files = smadi_files[in_range(smadi_dates)]
    smadi_dates = smadi_dates[in_range(smadi_dates)]
    esi_files   = esi_files[in_range(esi_dates)]
    esi_dates   = esi_dates[in_range(esi_dates)]

    cat(sprintf("Filtering ESI files by >= %d%% valid pixels...\n", MIN_VALID_PERCENT))
    val_info = lapply(seq_along(esi_files), function(i) {
        v = check_esi_validity(esi_files[i], MIN_VALID_PERCENT)
        list(file = esi_files[i], date = esi_dates[i], valid = v$valid,
             valid_percent = v$valid_percent, total_cells = v$total_cells, valid_cells = v$valid_cells)
    })
    val_df = do.call(rbind, lapply(val_info, as.data.frame))
    valid_dates = as.Date(val_df$date[val_df$valid])

    if (length(valid_dates) == 0) stop("No valid ESI dates after filtering.")

    # Template grid from first valid ESI
    template = rast(esi_files[which(esi_dates %in% valid_dates)[1]])

    cat("Building ESI median climatology (per DOY) from valid dates...\n")
    esi_clim = build_median_climatology(esi_files, esi_dates, valid_dates, template)
    if (is.null(esi_clim)) stop("Failed to build ESI climatology.")

    cat("Building SMADI median climatology (per DOY) using the same valid dates...\n")
    smadi_clim = build_median_climatology(smadi_files, smadi_dates, valid_dates, template)
    if (is.null(smadi_clim)) stop("Failed to build SMADI climatology.")

    cat("Preparing land/irrigation class map...\n")
    irr = crop_irrig_to_template(site$IRR_PATH, template)

    doys = intersect(names(esi_clim), names(smadi_clim))
    results = list()

    # Combined mask: template/irr not NA
    combined_mask = !is.na(template) & !is.na(irr)

    for (nm in doys) {
        rESI = esi_clim[[nm]]
        rSMADI = smadi_clim[[nm]]
        both_valid = !is.na(rESI) & !is.na(rSMADI)

        # Combined classes
        comb = cor_by_class(rSMADI, rESI, class_mask = combined_mask & both_valid, min_pixels = MIN_PIXELS)
        results[[length(results) + 1]] = data.frame(
            site = site$name, doy_name = nm, doy = as.integer(sub("DOY_", "", nm)),
            irrigation_class = 999, class_label = "combined_classes",
            n_pixels = comb["n_pixels"], abs_pearson = comb["abs_pearson"], p_pearson = comb["p_pearson"],
            abs_spearman = comb["abs_spearman"], p_spearman = comb["p_spearman"],
            stringsAsFactors = FALSE
        )

        # Individual classes
        for (cls in ANALYSIS_CLASSES) {
            class_mask = (irr == cls) & both_valid
            stats = cor_by_class(rSMADI, rESI, class_mask = class_mask, min_pixels = MIN_PIXELS)
            results[[length(results) + 1]] = data.frame(
                site = site$name, doy_name = nm, doy = as.integer(sub("DOY_", "", nm)),
                irrigation_class = cls, class_label = paste0("class_", cls),
                n_pixels = stats["n_pixels"], abs_pearson = stats["abs_pearson"], p_pearson = stats["p_pearson"],
                abs_spearman = stats["abs_spearman"], p_spearman = stats["p_spearman"],
                stringsAsFactors = FALSE
            )
        }
    }

    res = do.call(rbind, results)

    sum_by_class = res %>%
        group_by(site, irrigation_class, class_label) %>%
        summarise(
            n_doys = n(),
            mean_abs_pearson = mean(abs_pearson, na.rm = TRUE),
            median_abs_pearson = median(abs_pearson, na.rm = TRUE),
            mean_abs_spearman = mean(abs_spearman, na.rm = TRUE),
            median_abs_spearman = median(abs_spearman, na.rm = TRUE),
            sig_pearson = sum(p_pearson < 0.05, na.rm = TRUE),
            sig_spearman = sum(p_spearman < 0.05, na.rm = TRUE),
            .groups = "drop"
        )

    # Save
    dir.create(site$OUT_DIR, showWarnings = FALSE, recursive = TRUE)
    write.csv(res, file.path(site$OUT_DIR, sprintf("%s_climcorr_by_doy_and_class.csv", site$name)), row.names = FALSE)
    write.csv(sum_by_class, file.path(site$OUT_DIR, sprintf("%s_climcorr_summary_by_class.csv", site$name)), row.names = FALSE)

    list(
        site = site$name,
        n_doys = length(doys),
        results = res,
        summary = sum_by_class
    )
}

# =========================
# RUN ALL SITES (FROM CSV)
# =========================

sites = read_sites_csv(SITES_CSV)

# Sanity print
cat("Discovered sites from CSV:\n")
for (s in sites) {
    cat(sprintf(" - %s\n   SMADI: %s\n   ESI:   %s\n   IRR:   %s\n   OUT:   %s\n",
                s$name, s$SMADI_DIR, s$ESI_DIR, s$IRR_PATH, s$OUT_DIR))
}

all_site_summaries = lapply(sites, process_site)
cat("\nAll sites processed.\n")
