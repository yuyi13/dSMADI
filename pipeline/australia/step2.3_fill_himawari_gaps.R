#!/usr/bin/env Rscript
# Script: step2.3_fill_himawari_gaps.R
# Objective: Fill the cloud gaps of the cropped Himawari LST by linear interpolation in time over at most eight days.
# Author: Yi Yu (with assistance from Claude)
# Created: Unknown
# Last updated: 2024-08-02
# Inputs: Cropped Himawari LST of step 2.2.
# Outputs: <store>/2_himawari_lst_interp/<site>/AHI_ANU_LSTv1.4.1_interp_<yyyymmddThhmm>.nc
# Usage: Rscript pipeline/australia/step2.3_fill_himawari_gaps.R
# Dependencies: R packages ImageFusion, stringr

# Reference only: the paths below point to the internal storage where this step was run, so
# the script does not run elsewhere as written.

library(ImageFusion)
library(stringr)

# The site table gives the names of the 12 tiles.
site_df <- read.csv("/g/data/os22/users/yu/agri_drought/0_code/0_study_sites.csv")

for (k in 1:12) {
  print(paste0("processing the site ", k, " for ", site_df$sitename[k]))

  # Input and output folders.
  himawari_lst <- paste0("/scratch/os22/yy4778/agri_drought/2_himawari_lst/", site_df$sitename[k], "/")
  lst_interp   <- paste0("/scratch/os22/yy4778/agri_drought/2_himawari_lst_interp/", site_df$sitename[k], "/")

  if (!dir.exists(lst_interp)) {
    dir.create(lst_interp, recursive = TRUE)
  }

  himawari_lst_fl <- list.files(himawari_lst, pattern = "AHI_ANU_LST", full.names = TRUE)

  # Interpolate linearly between the clear values before and after a gap. The files are daily, so the
  # limit of 8 counts days. Values of 250 K or less count as missing.
  imginterp_task(filenames = himawari_lst_fl,
    dates = seq_along(himawari_lst_fl), limit_days = 8,
    invalid_ranges = "[-inf,250]",
    out_prefix = lst_interp)

  output_lst_fl  <- list.files(lst_interp, pattern = "AHI_ANU_LST", full.names = TRUE)
  lst_fl_newname <- str_replace_all(output_lst_fl, "cloudrm_", "interp_")
  file.rename(output_lst_fl, lst_fl_newname)

}
