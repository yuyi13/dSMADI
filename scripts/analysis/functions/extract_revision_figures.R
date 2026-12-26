#!/usr/bin/env Rscript
# Script: extract_revision_figures.R
# Objective: Extract the source data of Fig. 11, of Figs. S1, S9 to S13, S15 and S16 and of Tables S1 to S7 from the result tables of the tower-pixel, ECOSTRESS and northern-site analyses.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-25
# Inputs: <store>/agri_drought/9_revision2/tables/*.csv, written by the scripts of steps 2 and 5 to 8
# Outputs: scripts/figures/source_data/fig{11,S01,S09,S10,S11,S12,S13,S15,S16}_*.csv and tabS*.csv
# Usage: Sourced by scripts/analysis/step9.1_extract_figure_source_data.R, which calls extract_fig<NN>() and extract_tabS<NN>() with data_root, layers_root and out_dir
# Dependencies: base R; extraction_helpers.R

# The figures plot the values of the result tables as they are: the functions
# below select the plotted rows and columns and change no number. The order of
# the rows is kept as well, because it decides which jitter a point gets in the
# rain-cloud figures. layers_root belongs to the common interface of the
# extraction functions; these figures need no public layer.

# ----------------------------------------------------------------------------
# Shared helpers
# ----------------------------------------------------------------------------

# Read one result table and stop when a needed column is missing.
revision_read_table <- function(data_root, table_name, columns) {
  table_path <- file.path(data_root, "agri_drought", "9_revision2", "tables", table_name)
  if (!file.exists(table_path)) {
    stop("Missing result table: ", table_path)
  }

  table   <- utils::read.csv(table_path, stringsAsFactors = FALSE)
  missing <- setdiff(columns, names(table))
  if (length(missing) > 0) {
    stop("Column(s) missing in ", table_name, ": ", paste(missing, collapse = ", "))
  }
  table[, columns]
}

# Stop when a selection does not have the expected number of rows or holds a
# missing value in one of the plotted columns.
revision_check <- function(table, n_rows, plotted, file_name) {
  if (nrow(table) != n_rows) {
    stop(file_name, " has ", nrow(table), " rows, expected ", n_rows)
  }
  if (anyNA(table[, plotted])) {
    stop("Missing values in the plotted columns of ", file_name)
  }
  table
}

# ----------------------------------------------------------------------------
# Fig. 11 and Fig. S9: spatial correlations with ECOSTRESS ESI at Yanco
# ----------------------------------------------------------------------------

# Columns of the table of spatial correlations used by both figures.
FIG11_COLUMNS <- c("date", "region", "class_label", "variable", "n_full", "rho_full", "rho_subkm")

# Dates of the 31 scenes of Fig. 11: those with more than 100,000 valid
# irrigated pixels in the YNC tile and a correlation in the irrigation window.
fig11_scene_dates <- function(correlations) {
  dsmadi    <- correlations[correlations$variable == "dsmadi", ]
  in_tile   <- dsmadi$region == "YNC" & dsmadi$class_label == "irrigated" & dsmadi$n_full > 1e5
  in_window <- dsmadi$region == "ZOOM" & dsmadi$class_label %in% c("rainfed", "irrigated") & is.finite(dsmadi$rho_full)
  sort(intersect(dsmadi$date[in_tile], dsmadi$date[in_window]))
}

# Function: extract_fig11
# Objective: Write the spatial correlation of dSMADI with ESI of each scene, for three classes over the YNC tile and two classes over the irrigation window.
# Reads: yanco_spatial_signed_by_component.csv
# Writes: fig11_spatial_correlations_by_class.csv
extract_fig11 <- function(data_root, layers_root, out_dir) {
  file_name    <- "fig11_spatial_correlations_by_class.csv"
  correlations <- revision_read_table(data_root, "yanco_spatial_signed_by_component.csv", FIG11_COLUMNS)
  scene_dates  <- fig11_scene_dates(correlations)

  in_figure <- correlations$variable == "dsmadi" & correlations$date %in% scene_dates &
    ((correlations$region == "YNC" & correlations$class_label %in% c("rainfed", "irrigated", "non_crop")) |
      (correlations$region == "ZOOM" & correlations$class_label %in% c("rainfed", "irrigated")))
  plotted <- correlations[in_figure, c("date", "region", "class_label", "rho_full")]

  # The figure titles the 10 x 10 km irrigation window (region ZOOM) CIA.
  plotted$region[plotted$region == "ZOOM"] <- "CIA"

  revision_check(plotted, 31 * 5, "rho_full", file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# Function: extract_figS09
# Objective: Write the spatial correlations of dSMADI and its three components with ESI in the scenes of Fig. 11, for the full fields and the sub-kilometre anomalies over the YNC tile.
# Reads: yanco_spatial_signed_by_component.csv
# Writes: figS09_spatial_correlations_by_component.csv
extract_figS09 <- function(data_root, layers_root, out_dir) {
  file_name    <- "figS09_spatial_correlations_by_component.csv"
  correlations <- revision_read_table(data_root, "yanco_spatial_signed_by_component.csv", FIG11_COLUMNS)
  scene_dates  <- fig11_scene_dates(correlations)

  in_figure <- correlations$region == "YNC" & correlations$date %in% scene_dates &
    correlations$class_label %in% c("rainfed", "irrigated", "non_crop")
  plotted <- correlations[in_figure, c("date", "variable", "class_label", "rho_full", "rho_subkm")]

  revision_check(plotted, 31 * 4 * 3, c("rho_full", "rho_subkm"), file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# ----------------------------------------------------------------------------
# Fig. S1: sensitivity to the period of the normalisation bounds
# ----------------------------------------------------------------------------

# Function: extract_figS01
# Objective: Write the difference from the reference series, the share of weeks in the same drought class and the correlation with ESI for the reference period and 11 test periods at each site.
# Reads: bounds_sensitivity.csv
# Writes: figS01_bounds_sensitivity.csv
extract_figS01 <- function(data_root, layers_root, out_dir) {
  file_name <- "figS01_bounds_sensitivity.csv"
  plotted   <- revision_read_table(data_root, "bounds_sensitivity.csv", c("siteid", "variant", "mad", "class_same", "rho_esi"))

  revision_check(plotted, 12 * 12, c("mad", "class_same", "rho_esi"), file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# ----------------------------------------------------------------------------
# Fig. S10: controlled contrasts between index configurations
# ----------------------------------------------------------------------------

# Function: extract_figS10
# Objective: Write the change in agreement with tower-derived ESI of the six plotted pairs of configurations at each site.
# Reads: controlled_differences.csv
# Writes: figS10_controlled_contrasts.csv
extract_figS10 <- function(data_root, layers_root, out_dir) {
  file_name <- "figS10_controlled_contrasts.csv"
  contrasts <- c(
    "published_100m_vs_5km", "support_only_100m_vs_5km", "sm_product_at_100m",
    "sm_product_at_5km", "fusion_vs_native", "same_sm_smap_100m_vs_5km"
  )
  differences <- revision_read_table(
    data_root, "controlled_differences.csv",
    c("siteid", "reference", "contrast", "delta_agreement")
  )
  in_figure <- differences$reference == "esi_tower" & differences$contrast %in% contrasts
  plotted   <- differences[in_figure, c("siteid", "contrast", "delta_agreement")]

  # Adding zero turns the negative zero of one site into a plain zero, which
  # every installation of R writes in the same way.
  plotted$delta_agreement <- plotted$delta_agreement + 0

  revision_check(plotted, 12 * 6, "delta_agreement", file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# ----------------------------------------------------------------------------
# Fig. S11: correlations of the components with tower-derived ESI
# ----------------------------------------------------------------------------

# Function: extract_figS11
# Objective: Write the correlation with tower-derived ESI, its 95% confidence interval and the number of weeks for five series at two scales and each site.
# Reads: component_correlations.csv
# Writes: figS11_component_correlations.csv
extract_figS11 <- function(data_root, layers_root, out_dir) {
  file_name <- "figS11_component_correlations.csv"
  plotted   <- revision_read_table(
    data_root, "component_correlations.csv",
    c("siteid", "scale", "variable", "n_weeks_esi", "rho_esi_tower", "ci_low", "ci_high")
  )

  revision_check(plotted, 12 * 2 * 5, c("n_weeks_esi", "rho_esi_tower", "ci_low", "ci_high"), file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# ----------------------------------------------------------------------------
# Fig. S12: correlations within terciles of in-situ soil moisture
# ----------------------------------------------------------------------------

# Function: extract_figS12
# Objective: Write the 2,000 bootstrap replicates of the correlation between 100 m dSMADI and tower-derived ESI in each soil moisture tercile, and the numbers of weeks, for the 10 sites with enough weeks.
# Reads: regime_bootstrap.csv, regime_stratification.csv
# Writes: figS12_bootstrap_correlations.csv, figS12_number_of_weeks.csv
extract_figS12 <- function(data_root, layers_root, out_dir) {
  terciles   <- c("dry", "intermediate", "wet")
  index_name <- "cfg_F_100m_grafs"
  replicates <- revision_read_table(data_root, "regime_bootstrap.csv", c("siteid", "stratum", "index", "replicate", "rho"))
  strata     <- revision_read_table(data_root, "regime_stratification.csv", c("siteid", "stratum", "index", "n_weeks"))
  replicates <- replicates[replicates$index == index_name, ]
  strata     <- strata[strata$index == index_name, ]
  sites      <- unique(replicates$siteid)

  # One row per site and replicate, with one column per tercile. The wide table
  # takes about a tenth of the size of the original one.
  site_tables <- lapply(sites, function(siteid) {
    site_df      <- replicates[replicates$siteid == siteid, ]
    replicate_id <- seq_len(2000)
    site_table   <- data.frame(siteid = siteid, replicate = replicate_id)
    for (tercile in terciles) {
      tercile_df            <- site_df[site_df$stratum == tercile, ]
      site_table[[tercile]] <- tercile_df$rho[match(replicate_id, tercile_df$replicate)]
    }
    site_table
  })
  file_name <- "figS12_bootstrap_correlations.csv"
  plotted   <- revision_check(do.call(rbind, site_tables), 10 * 2000, terciles, file_name)
  write_table(plotted, file.path(out_dir, file_name))

  # Weeks of each site: in total (the row of the dry minus wet contrast) and in
  # each tercile.
  weeks_of <- function(stratum) {
    stratum_df <- strata[strata$stratum == stratum, ]
    stratum_df$n_weeks[match(sites, stratum_df$siteid)]
  }
  file_name <- "figS12_number_of_weeks.csv"
  week_df   <- data.frame(
    siteid         = sites,
    n_weeks        = weeks_of("dry_minus_wet"),
    n_dry          = weeks_of("dry"),
    n_intermediate = weeks_of("intermediate"),
    n_wet          = weeks_of("wet")
  )
  revision_check(week_df, 10, c("n_weeks", "n_dry", "n_intermediate", "n_wet"), file_name)
  write_table(week_df, file.path(out_dir, file_name))
}

# ----------------------------------------------------------------------------
# Fig. S13: lagged correlations
# ----------------------------------------------------------------------------

# Function: extract_figS13
# Objective: Write the lagged correlations of the deseasonalised weekly anomalies of the five plotted pairs of series at each site.
# Reads: lead_lag.csv
# Writes: figS13_lagged_correlations.csv
extract_figS13 <- function(data_root, layers_root, out_dir) {
  file_name <- "figS13_lagged_correlations.csv"
  pairs     <- c("dsmadi_lag14_vs_esi", "dsmadi_lag0_vs_esi", "dsmadi_lagm14_vs_esi", "esi_vs_sm_surface", "esi_vs_sm_root")
  lags      <- revision_read_table(data_root, "lead_lag.csv", c("siteid", "pair", "series", "lag_weeks", "n", "rho"))
  plotted   <- lags[lags$series == "anomaly" & lags$pair %in% pairs, c("siteid", "pair", "lag_weeks", "n", "rho")]
  names(plotted)[names(plotted) == "n"] <- "n_weeks"

  # 17 lags for 12 sites, and for the 7 sites with at least 40 weeks of
  # root-zone soil moisture. The cells of rho are empty where the anomalies of a
  # site share fewer than 10 weeks; the figure uses the values from at least 40
  # weeks only, which have to be complete.
  revision_check(plotted, 17 * (4 * 12 + 7), "n_weeks", file_name)
  if (anyNA(plotted$rho[plotted$n_weeks >= 40])) {
    stop("Missing values in the plotted rows of ", file_name)
  }
  write_table(plotted, file.path(out_dir, file_name))
}

# ----------------------------------------------------------------------------
# Fig. S15: propagated uncertainty
# ----------------------------------------------------------------------------

# Function: extract_figS15
# Objective: Write the weekly index with its 5th and 95th percentiles over 500 Monte Carlo realisations at four sites, and the median weekly standard deviation of seven scenarios at each site.
# Reads: uncertainty_weekly_envelopes.csv, uncertainty_summary.csv
# Writes: figS15_weekly_envelopes.csv, figS15_weekly_sd_by_source.csv
extract_figS15 <- function(data_root, layers_root, out_dir) {
  # Weeks without data stay in the table with empty cells, so that the figure
  # shows them as gaps.
  envelopes <- revision_read_table(
    data_root, "uncertainty_weekly_envelopes.csv",
    c("siteid", "week", "reference", "q05", "q95")
  )
  write_table(envelopes, file.path(out_dir, "figS15_weekly_envelopes.csv"))

  file_name <- "figS15_weekly_sd_by_source.csv"
  plotted   <- revision_read_table(data_root, "uncertainty_summary.csv", c("siteid", "scenario", "sd_median"))
  revision_check(plotted, 12 * 7, "sd_median", file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# ----------------------------------------------------------------------------
# Fig. S16: decomposition under six configurations
# ----------------------------------------------------------------------------

# Function: extract_figS16
# Objective: Write the relative importance of the three components under the six plotted configurations at each site.
# Reads: decomposition_common_sm.csv
# Writes: figS16_relative_importance_by_configuration.csv
extract_figS16 <- function(data_root, layers_root, out_dir) {
  file_name <- "figS16_relative_importance_by_configuration.csv"

  # Codes without commas for the configuration names of the table.
  codes <- c(
    "5 km, SMAP (published)"       = "smap_5km",
    "5 km, S-GRAFS"                = "sgrafs_5km",
    "5 km support, fused, S-GRAFS" = "sgrafs_fused_5km",
    "100 m, SMAP"                  = "smap_100m",
    "100 m, S-GRAFS (published)"   = "sgrafs_100m",
    "Tower (in-situ SM and LST)"   = "tower"
  )
  importance               <- revision_read_table(data_root, "decomposition_common_sm.csv", c("siteid", "config", "rsmci", "rtci", "vcilag"))
  importance$configuration <- unname(codes[importance$config])
  plotted <- importance[!is.na(importance$configuration), c("siteid", "configuration", "rsmci", "rtci", "vcilag")]

  revision_check(plotted, 12 * 6, c("rsmci", "rtci", "vcilag"), file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# ----------------------------------------------------------------------------
# Tables S1 to S7 of the supplement
# ----------------------------------------------------------------------------

# Function: extract_tabS01
# Objective: Write the correlations of the eight printed configurations with ESI, surface and root-zone soil moisture at the towers.
# Reads: controlled_configurations.csv
# Writes: tabS01_configurations.csv
extract_tabS01 <- function(data_root, layers_root, out_dir) {
  file_name <- "tabS01_configurations.csv"
  printed   <- c(
    "cfg_A_5km_smap", "cfg_B_5km_grafs", "cfg_C2_native_smap", "cfg_C_native_grafs",
    "cfg_D_fused5km_grafs", "cfg_E_fused1km_grafs", "cfg_G_100m_smap", "cfg_F_100m_grafs"
  )
  all_rows <- revision_read_table(data_root, "controlled_configurations.csv", c("siteid", "reference", "config", "n_weeks", "rho"))
  plotted  <- all_rows[all_rows$reference %in% c("esi_tower", "sm_surface", "sm_root") & all_rows$config %in% printed, ]

  # 12 towers with ESI and surface soil moisture, and 7 with root-zone soil moisture.
  revision_check(plotted, (12 + 12 + 7) * 8, c("n_weeks", "rho"), file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# Function: extract_tabS02
# Objective: Write the availability of the Landsat-only index and of dSMADI at the towers, and their correlations on common days.
# Reads: landsat_only_summary.csv
# Writes: tabS02_landsat_only.csv
extract_tabS02 <- function(data_root, layers_root, out_dir) {
  file_name <- "tabS02_landsat_only.csv"
  counts    <- c("n_landsat_index_days", "n_fused_index_days", "pct_weeks_landsat", "pct_weeks_fused", "n_common_days", "n_common_esi_days")
  plotted   <- revision_read_table(
    data_root, "landsat_only_summary.csv",
    c("siteid", counts, "rho_fused_vs_landsat", "rho_esi_landsat", "rho_esi_fused")
  )
  revision_check(plotted, 12, counts, file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# Function: extract_tabS03
# Objective: Write the correlations of the index components with ESI and with their tower counterparts.
# Reads: component_correlations.csv
# Writes: tabS03_components.csv
extract_tabS03 <- function(data_root, layers_root, out_dir) {
  file_name <- "tabS03_components.csv"
  plotted   <- revision_read_table(
    data_root, "component_correlations.csv",
    c("siteid", "scale", "variable", "n_weeks_esi", "rho_esi_tower", "rho_tower_counterpart")
  )
  revision_check(plotted, 12 * 2 * 5, c("n_weeks_esi", "rho_esi_tower"), file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# Function: extract_tabS04
# Objective: Write the correlations between the index from the Australian inputs and from the inputs of the northern sites.
# Reads: input_stack_sensitivity.csv
# Writes: tabS04_input_stack.csv
extract_tabS04 <- function(data_root, layers_root, out_dir) {
  file_name <- "tabS04_input_stack.csv"
  plotted   <- revision_read_table(
    data_root, "input_stack_sensitivity.csv",
    c("siteid", "n_weeks", "r_rsmci", "r_rtci", "r_vcilag", "r_index_vs_native", "r_index_vs_5km",
      "n_weeks_esi", "rho_esi_aus_stack", "rho_esi_alt_stack")
  )
  revision_check(plotted, 12, names(plotted), file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# Function: extract_tabS05
# Objective: Write the correlations of the index components with their tower counterparts at the three northern sites.
# Reads: northern_components.csv
# Writes: tabS05_northern_components.csv
extract_tabS05 <- function(data_root, layers_root, out_dir) {
  file_name <- "tabS05_northern_components.csv"
  plotted   <- revision_read_table(data_root, "northern_components.csv", c("site_id", "variable", "scale", "n_weeks", "pearson"))
  revision_check(plotted, 3 * 4 * 3, c("n_weeks", "pearson"), file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# Function: extract_tabS06
# Objective: Write the relative importance of the components by land cover class in the 5 km map.
# Reads: decomposition_landcover_5km.csv
# Writes: tabS06_land_cover_5km.csv
extract_tabS06 <- function(data_root, layers_root, out_dir) {
  file_name <- "tabS06_land_cover_5km.csv"
  medians   <- c("rsmci_median", "rtci_median", "vcilag_median")
  plotted   <- revision_read_table(data_root, "decomposition_landcover_5km.csv", c("region", "landcover", "n_pixels", medians))
  revision_check(plotted, 11, c("n_pixels", medians), file_name)
  write_table(plotted, file.path(out_dir, file_name))
}

# Function: extract_tabS07
# Objective: Write the relative importance of the components by land cover class in the 100 m map of each tile.
# Reads: decomposition_landcover_100m.csv
# Writes: tabS07_land_cover_100m.csv
extract_tabS07 <- function(data_root, layers_root, out_dir) {
  file_name <- "tabS07_land_cover_100m.csv"
  medians   <- c("rsmci_median", "rtci_median", "vcilag_median")
  plotted   <- revision_read_table(data_root, "decomposition_landcover_100m.csv", c("siteid", "landcover", "n_pixels", medians))
  revision_check(plotted, 75, c("n_pixels", medians), file_name)
  write_table(plotted, file.path(out_dir, file_name))
}
