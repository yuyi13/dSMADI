#!/usr/bin/env Rscript
# Script: step9.1_extract_figure_source_data.R
# Objective: Extract the compact source data of the scripted figures and of the tables of the supplement from the processing store into scripts/figures/source_data/.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-25
# Inputs: The processing store named by DSMADI_DATA_ROOT and the public layers named by DSMADI_LAYERS_ROOT (outlines, WorldCover, SPEI).
# Outputs: scripts/figures/source_data/fig*.{csv,tif,geojson} and tabS*.csv, or the folder named by DSMADI_SOURCE_DATA_DIR.
# Usage: DSMADI_DATA_ROOT=<store> DSMADI_LAYERS_ROOT=<layers> Rscript scripts/analysis/step9.1_extract_figure_source_data.R [fig04 figS01 tabS01 ...]
# Dependencies: R package terra; ncdf4 for some figures; utils, stats

# Reference only: the processing store is not public. The step was run in
# December 2026, and its outputs are the files in scripts/figures/source_data/.
# The extraction functions sit in functions/extract_*.R, one per figure or
# table and grouped by the kind of data; the shared writers are in
# functions/extraction_helpers.R.

script_file   <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
# R writes a space in the path of the script as ~+~.
script_file   <- gsub("~+~", " ", script_file, fixed = TRUE)
script_dir    <- dirname(normalizePath(script_file))
functions_dir <- file.path(script_dir, "functions")

source(file.path(functions_dir, "extraction_helpers.R"))
for (function_file in sort(list.files(functions_dir, pattern = "^extract_.*\\.R$", full.names = TRUE))) {
  source(function_file)
}

# Every function named extract_fig<NN> or extract_tabS<NN> is one extraction. All
# take the same three folders: the store, the public layers and the output folder.
EXTRACTIONS <- sort(sub("^extract_", "", ls(pattern = "^extract_(fig|tabS)")))

# Run the requested extractions, or all of them when none is named.
main <- function() {
  data_root   <- Sys.getenv("DSMADI_DATA_ROOT")
  layers_root <- Sys.getenv("DSMADI_LAYERS_ROOT")
  out_dir     <- Sys.getenv("DSMADI_SOURCE_DATA_DIR", unset = file.path(script_dir, "..", "figures", "source_data"))
  requested   <- commandArgs(trailingOnly = TRUE)

  if (length(requested) == 0) {
    requested <- EXTRACTIONS
  }
  unknown <- setdiff(requested, EXTRACTIONS)
  if (length(unknown) > 0) {
    stop("Unknown extraction(s): ", paste(unknown, collapse = ", "), ". Choose from: ", paste(EXTRACTIONS, collapse = ", "))
  }
  if (!dir.exists(data_root)) {
    stop("Processing store not found: '", data_root, "'. Set DSMADI_DATA_ROOT.")
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (extraction in requested) {
    message("== ", extraction)
    get(paste0("extract_", extraction))(data_root, layers_root, out_dir)
  }
}

main()
