#!/usr/bin/env Rscript
# Script: test_paths_file.R
# Objective: Check that the R steps find the paths file and stop with a clear message when they cannot use it.
# Author: Yi Yu (with assistance from Claude)
# Created: 2026-12-22
# Last updated: 2026-12-25
# Inputs: Functions of functions/global_helpers.R, config/paths.example.yaml, and temporary paths files.
# Outputs: The line "test_paths_file.R passed", or an error.
# Usage: Rscript pipeline/global/tests/test_paths_file.R
# Dependencies: R package yaml

# Folder of the workflow. R writes a space in the path of the script as ~+~.
test_file     <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
test_file     <- gsub("~+~", " ", test_file, fixed = TRUE)
workflow_root <- dirname(dirname(normalizePath(test_file)))
source(file.path(workflow_root, "functions", "global_helpers.R"))

# Run an expression that must fail and return its error message.
error_message <- function(expression) {
  tryCatch({
    expression
    stop("no error")
  }, error = function(error) conditionMessage(error))
}

folder       <- tempfile("paths_")
dir.create(folder)
example_path <- file.path(workflow_root, "config", "paths.example.yaml")
paths_file   <- file.path(folder, "paths.yaml")

# The unfilled example is rejected.
stopifnot(grepl("paths.scratch_root still holds the placeholder", error_message(load_paths(example_path))))

# A filled file is joined with the settings and the site table.
content                    <- yaml::read_yaml(example_path)
content$paths$scratch_root <- file.path(folder, "work")
content$paths$result_root  <- file.path(folder, "results")
content$paths$figure_root  <- file.path(folder, "figures")
yaml::write_yaml(content, paths_file)
Sys.setenv(DSMADI_PATHS = paths_file)
config <- read_workflow_config(file.path(workflow_root, "workflow_config.yaml"))
stopifnot(identical(config$paths$scratch_root, file.path(folder, "work")))
stopifnot(identical(config$paths$site_table, file.path(workflow_root, "config", "sites.csv")))
stopifnot(identical(config$earth_engine$project, "your-earth-engine-project"))
stopifnot(identical(config$dates$vci_lag_days, 14L))

# A relative folder and a missing entry are rejected.
relative                    <- content
relative$paths$scratch_root <- "work"
yaml::write_yaml(relative, paths_file)
stopifnot(grepl("paths.scratch_root must be an absolute path", error_message(load_paths(paths_file))))
incomplete                   <- content
incomplete$paths$result_root <- NULL
yaml::write_yaml(incomplete, paths_file)
stopifnot(grepl("Paths file lacks result_root", error_message(load_paths(paths_file))))

# A missing file is reported, with and without the variable.
Sys.setenv(DSMADI_PATHS = file.path(folder, "absent.yaml"))
stopifnot(grepl("DSMADI_PATHS names a file that does not exist", error_message(locate_paths_file(folder))))
Sys.unsetenv("DSMADI_PATHS")
stopifnot(grepl("No paths file found. Copy", error_message(locate_paths_file(folder))))

unlink(folder, recursive = TRUE)
cat("test_paths_file.R passed\n")
