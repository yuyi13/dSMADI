#!/usr/bin/env Rscript
# Script: rel_imp_pixelwise.R
# Objective: Provide shared Australian dSMADI analysis helpers from rel_imp_pixelwise.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: Objects and paths supplied by calling analysis scripts.
# Outputs: Reusable functions and derived R objects.
# Usage: Rscript 2_experimental_scripts/au/functions/rel_imp_pixelwise.R
# Dependencies: R packages and external tools documented in the script body.

# function to calculate relative importance for each pixel
rel_imp = function(combined_ts){

    # combined time series must be able to be equally divided into 4 components
    main_ts  = as.numeric(combined_ts[1:(length(combined_ts)/4)]) # main time series
    comp1_ts = as.numeric(combined_ts[(length(combined_ts)/4+1):(length(combined_ts)/2)]) # component 1
    comp2_ts = as.numeric(combined_ts[(length(combined_ts)/2+1):(3*length(combined_ts)/4)]) # component 2
    comp3_ts = as.numeric(combined_ts[(3*length(combined_ts)/4+1):length(combined_ts)]) # component 3

    df = data.frame(main=main_ts, comp1=comp1_ts, comp2=comp2_ts, comp3=comp3_ts)
    df[df == 0] = NA
    df = na.omit(df)

    if (nrow(df) >= (length(combined_ts)/12)){ # at least 33% of the time series are not missing

        # log-transform the variables to convert multiplicative relationship to additive
        log_lm  = lm(log(main) ~ log(comp1) + log(comp2) + log(comp3), data=df)
        rel_imp = try(calc.relimp(log_lm, rela=TRUE))

        if (class(rel_imp) != 'try-error'){

            return(rel_imp$lmg)

        } else {

            return(c(NA, NA, NA))
        }

    } else {

        return(c(NA, NA, NA))
    }
}
