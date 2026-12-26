#!/usr/bin/env Rscript
# Script: tabS01_S07_supplement_tables.R
# Objective: Rebuild Tables S1 to S7 of the supplement, with the rounding of the paper.
# Author: Yi Yu (with assistance from Codex and Claude)
# Created: 2026-12-25
# Last updated: 2026-12-25
# Inputs: scripts/figures/source_data/tabS01_*.csv to tabS07_*.csv
# Outputs: scripts/figures/outputs/tabS01_*.csv to tabS07_*.csv, one file per table
# Usage: Rscript scripts/figures/tabS01_S07_supplement_tables.R
# Dependencies: base R; figure_utils.R

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
source(file.path(dirname(normalizePath(script_file)), "figure_utils.R"))

# Order of the towers in the tables, with their land cover class (IGBP).
SITE_IGBP <- c(
  CPR = "SAV", RIG = "CRO", YNC = "CRO", WHR = "EBF", GAP = "GRA", GIN = "WSA",
  CUM = "EBF", SAM = "GRA", WOM = "EBF", TUM = "EBF", ALP = "GRA", WAR = "EBF"
)

# Read the source data of one table.
read_source <- function(file_name) {
  read.csv(source_data_path(file_name), stringsAsFactors = FALSE)
}

# Numbers with a fixed number of decimals, as in the paper: an empty cell for a missing value and no
# minus sign in front of a zero.
fixed <- function(values, digits = 2) {
  text <- sprintf("%.*f", digits, values)
  text <- sub("^-(0(\\.0+)?)$", "\\1", text)
  ifelse(is.na(values), "", text)
}

# Values of one column for the requested keys, in their order.
pick <- function(rows, key_column, keys, value_column) {
  rows[[value_column]][match(keys, rows[[key_column]])]
}

# Table S1: correlation of the weekly index under eight configurations with ESI and soil moisture.
# The last row of each part holds the medians of the sites.
table_s01 <- function() {
  rows    <- read_source("tabS01_configurations.csv")
  configs <- c(
    A = "cfg_A_5km_smap", B = "cfg_B_5km_grafs", C2 = "cfg_C2_native_smap", C = "cfg_C_native_grafs",
    D = "cfg_D_fused5km_grafs", E = "cfg_E_fused1km_grafs", G = "cfg_G_100m_smap", F = "cfg_F_100m_grafs"
  )
  references <- c(
    esi_tower  = "Tower-derived ESI",
    sm_surface = "In-situ surface SM",
    sm_root    = "In-situ root-zone SM (20-100 cm)"
  )
  parts <- lapply(names(references), function(reference) {
    part         <- rows[rows$reference == reference, ]
    sites        <- intersect(names(SITE_IGBP), part$siteid)
    correlations <- sapply(configs, function(config) pick(part[part$config == config, ], "siteid", sites, "rho"))
    n_weeks      <- pick(part, "siteid", sites, "n_weeks")
    medians      <- apply(correlations, 2, median)
    data.frame(
      comparison_variable = references[[reference]],
      site                = c(sites, "Median"),
      igbp                = c(SITE_IGBP[sites], ""),
      n_weeks             = c(n_weeks, ""),
      apply(rbind(correlations, medians), 2, fixed),
      row.names           = NULL
    )
  })
  do.call(rbind, parts)
}

# Table S2: availability of a Landsat-only index and of dSMADI, and their agreement on common days.
table_s02 <- function() {
  rows <- read_source("tabS02_landsat_only.csv")
  rows <- rows[match(names(SITE_IGBP), rows$siteid), ]
  data.frame(
    site                  = rows$siteid,
    igbp                  = SITE_IGBP,
    days_landsat          = rows$n_landsat_index_days,
    days_dsmadi           = rows$n_fused_index_days,
    weeks_landsat_percent = fixed(rows$pct_weeks_landsat, 0),
    weeks_dsmadi_percent  = fixed(rows$pct_weeks_fused, 0),
    n_common_days         = rows$n_common_days,
    r_common_days         = fixed(rows$rho_fused_vs_landsat),
    n_days_with_esi       = rows$n_common_esi_days,
    r_esi_landsat         = fixed(rows$rho_esi_landsat),
    r_esi_dsmadi          = fixed(rows$rho_esi_fused)
  )
}

# Table S3: correlations of the components with ESI and with their tower counterparts.
table_s03 <- function() {
  rows      <- read_source("tabS03_components.csv")
  variables <- c(rsmci = "rsmci", rtci = "rtci", vci_lag = "vcilag", rsmci_x_rtci = "partial", full_index = "full")
  in_situ   <- c(tower_rsmci = "rsmci", tower_rtci = "rtci", tower_rsmci_x_rtci = "partial")
  parts     <- list()
  for (site in names(SITE_IGBP)) {
    for (scale in c("5km", "100m")) {
      part                       <- rows[rows$siteid == site & rows$scale == scale, ]
      with_esi                   <- fixed(pick(part, "variable", variables, "rho_esi_tower"))
      with_tower                 <- fixed(pick(part, "variable", in_situ, "rho_tower_counterpart"))
      parts[[length(parts) + 1]] <- data.frame(
        site    = site,
        igbp    = SITE_IGBP[[site]],
        scale   = scale,
        n_weeks = part$n_weeks_esi[1],
        as.list(setNames(with_esi, names(variables))),
        as.list(setNames(with_tower, names(in_situ)))
      )
    }
  }
  do.call(rbind, parts)
}

# Table S4: the index from the inputs of the northern sites against the index from the Australian
# inputs.
table_s04 <- function() {
  rows <- read_source("tabS04_input_stack.csv")
  rows <- rows[match(names(SITE_IGBP), rows$siteid), ]
  data.frame(
    site              = rows$siteid,
    igbp              = SITE_IGBP,
    n_weeks           = rows$n_weeks,
    rsmci             = fixed(rows$r_rsmci),
    rtci              = fixed(rows$r_rtci),
    vci_lag           = fixed(rows$r_vcilag),
    index_vs_native   = fixed(rows$r_index_vs_native),
    index_vs_5km      = fixed(rows$r_index_vs_5km),
    n_weeks_esi       = rows$n_weeks_esi,
    r_esi_australian  = fixed(rows$rho_esi_aus_stack),
    r_esi_substituted = fixed(rows$rho_esi_alt_stack)
  )
}

# Table S5: components at 5 km and 100 m against their tower counterparts at the northern sites.
table_s05 <- function() {
  rows       <- read_source("tabS05_northern_components.csv")
  components <- c(rsmci = "rSMCI", rtci = "rTCI", vci_lagged = "VCI_lag", smadi_log = "Full index")
  grid       <- expand.grid(variable = names(components), site_id = c("US-Mo3", "CH-Oe2", "CN-Dmn"), stringsAsFactors = FALSE)
  row_key    <- paste(rows$site_id, rows$variable, rows$scale)
  position   <- function(scale) match(paste(grid$site_id, grid$variable, scale), row_key)
  data.frame(
    site            = grid$site_id,
    component       = components[grid$variable],
    n_weeks         = rows$n_weeks[position("moderate")],
    `5km_vs_tower`  = fixed(rows$pearson[position("moderate")]),
    `100m_vs_tower` = fixed(rows$pearson[position("highres")]),
    `5km_vs_100m`   = fixed(rows$pearson[position("moderate_vs_highres")]),
    check.names     = FALSE
  )
}

# Table S6: relative importance of the components by land cover class in the 5 km map.
table_s06 <- function() {
  rows    <- read_source("tabS06_land_cover_5km.csv")
  regions <- c(AUS = "Australia", WSZ = "Wheat-sheep zone")
  rows    <- rows[order(match(rows$region, names(regions)), -rows$n_pixels), ]
  data.frame(
    region     = regions[rows$region],
    land_cover = rows$landcover,
    n_cells    = rows$n_pixels,
    rsmci      = fixed(rows$rsmci_median),
    rtci       = fixed(rows$rtci_median),
    vci_lag    = fixed(rows$vcilag_median)
  )
}

# Table S7: the same for the 100 m maps, as the mean of the tile medians weighted with the number of
# pixels, and the range of VCI_lag among the tiles.
table_s07 <- function() {
  rows    <- read_source("tabS07_land_cover_100m.csv")
  classes <- split(rows, rows$landcover)
  pixels  <- sapply(classes, function(part) sum(part$n_pixels))
  classes <- classes[order(-pixels)]
  pooled  <- function(column) sapply(classes, function(part) weighted.mean(part[[column]], part$n_pixels))
  data.frame(
    land_cover      = names(classes),
    n_tiles         = sapply(classes, nrow),
    n_pixels        = sapply(classes, function(part) sum(part$n_pixels)),
    rsmci           = fixed(pooled("rsmci_median")),
    rtci            = fixed(pooled("rtci_median")),
    vci_lag         = fixed(pooled("vcilag_median")),
    vci_lag_lowest  = fixed(sapply(classes, function(part) min(part$vcilag_median))),
    vci_lag_highest = fixed(sapply(classes, function(part) max(part$vcilag_median)))
  )
}

tables <- list(
  tabS01_configurations      = table_s01,
  tabS02_landsat_only        = table_s02,
  tabS03_components          = table_s03,
  tabS04_input_stack         = table_s04,
  tabS05_northern_components = table_s05,
  tabS06_land_cover_5km      = table_s06,
  tabS07_land_cover_100m     = table_s07
)
for (table_name in names(tables)) {
  file_path <- output_path(paste0(table_name, ".csv"))
  write.csv(tables[[table_name]](), file_path, row.names = FALSE, quote = FALSE)
  message("Wrote ", file_path)
}
