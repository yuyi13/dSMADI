#!/usr/bin/env Rscript
# Script: rel_imp_deterministic.R
# Objective: Provide shared Australian dSMADI analysis helpers from rel_imp_deterministic.R.
# Author: Yi Yu
# Created: 2025-12-14
# Last updated: 2026-08-25
# Inputs: Objects and paths supplied by calling analysis scripts.
# Outputs: Reusable functions and derived R objects.
# Usage: Rscript 2_experimental_scripts/au/functions/rel_imp_deterministic.R
# Dependencies: R packages and external tools documented in the script body.

# Function to calculate relative importance for SMADI deterministic function
# Uses variance decomposition approach suitable for deterministic functions
# UPDATED: fixes preprocessing; corrects Method 1 linearization; replaces Method 2 with Jansen/Saltelli Sobol;
#          replaces Method 3 with permutation-based Shapley effects estimator (no external packages).
# ADDED: method argument for flexible execution

rel_imp_deterministic = function(combined_ts, method = "all"){
    
    # Validate method argument
    valid_methods <- c("all", "taylor", "sobol", "shapley")
    if (!method %in% valid_methods) {
        stop("Method must be one of: ", paste(valid_methods, collapse = ", "))
    }
    
    # Extract time series components
    n = length(combined_ts)/4
    main_ts  = as.numeric(combined_ts[1:n])
    comp1_ts = as.numeric(combined_ts[(n+1):(2*n)])    # a
    comp2_ts = as.numeric(combined_ts[(2*n+1):(3*n)])  # b
    comp3_ts = as.numeric(combined_ts[(3*n+1):(4*n)])  # c
    
    df = data.frame(y=main_ts, a=comp1_ts, b=comp2_ts, c=comp3_ts)
    
    # ---- PREPROCESSING (safer): keep zeros; drop non-finite; require c > 0 ----
    df = subset(df, is.finite(a) & is.finite(b) & is.finite(c) & c > 0)
    df = df[is.finite(df$y), , drop = FALSE]
    
    if (nrow(df) >= n/3){  # at least 33% non-missing
        
        # Utility: SMADI function
        smadi_func = function(a, b, c) {
            log(a * b / c + 1) / log(40)
        }
        
        # Initialize results list
        results = list()
        
        # ======================
        # Method 1: Variance Decomposition using Local Derivatives
        # ======================
        if (method %in% c("all", "taylor")) {
            # Use gradient-at-mean linearization with covariance; split covariance terms equally
            abar <- mean(df$a); bbar <- mean(df$b); cbar <- mean(df$c)
            den  <- log(40) * (1 + (abar*bbar/cbar))
            g    <- c( bbar/(cbar*den),
                       abar/(cbar*den),
                      -abar*bbar/(cbar^2*den) )  # gradient wrt (a,b,c)
            S <- stats::cov(df[, c("a","b","c")], use="complete.obs")
            if (any(!is.finite(S))) S <- diag(rep(0,3))
            
            # diagonal (main) pieces
            main_contribs <- (g^2) * diag(S)
            # split covariance equally between the two variables
            cov_contribs  <- c(0,0,0)
            cov_contribs[1] <- cov_contribs[1] + g[1]*g[2]*2*S[1,2]*0.5 + g[1]*g[3]*2*S[1,3]*0.5
            cov_contribs[2] <- cov_contribs[2] + g[1]*g[2]*2*S[1,2]*0.5 + g[2]*g[3]*2*S[2,3]*0.5
            cov_contribs[3] <- cov_contribs[3] + g[1]*g[3]*2*S[1,3]*0.5 + g[2]*g[3]*2*S[2,3]*0.5
            contribs <- main_contribs + cov_contribs
            contribs[!is.finite(contribs)] <- 0
            total_contrib <- sum(contribs)
            rel_imp_taylor <- if (total_contrib > 0) contribs/total_contrib else c(NA,NA,NA)
            
            results$taylor <- rel_imp_taylor
        }
        
        # ======================
        # Method 2: Monte Carlo Sobol First-Order Indices (Jansen estimator)
        # ======================
        if (method %in% c("all", "sobol")) {
            set.seed(123)
            nS <- 2000
            
            # Bootstrap samplers from empirical marginals
            samp <- function(x, n) sample(x, n, replace = TRUE)
            A <- cbind(samp(df$a, nS), samp(df$b, nS), samp(df$c, nS))
            B <- cbind(samp(df$a, nS), samp(df$b, nS), samp(df$c, nS))
            
            fA <- smadi_func(A[,1], A[,2], A[,3])
            fB <- smadi_func(B[,1], B[,2], B[,3])
            Vy <- stats::var(c(fA, fB))  # more stable
            
            sob_first <- numeric(3)
            for (i in 1:3){
                ABi <- A
                ABi[, i] <- B[, i]
                fABi <- smadi_func(ABi[,1], ABi[,2], ABi[,3])
                # Jansen first-order: S_i = 1 - (1/(2N Var(Y))) * mean( (fB - fABi)^2 )
                sob_first[i] <- 1 - mean( (fB - fABi)^2 ) / (2 * Vy)
            }
            # Clip to [0,1] and renormalize to sum to 1 for "relative importance"
            sob_first[!is.finite(sob_first)] <- 0
            sob_first <- pmax(0, pmin(1, sob_first))
            total_S <- sum(sob_first)
            rel_imp_sobol <- if (total_S > 0) sob_first/total_S else c(NA,NA,NA)
            
            results$sobol <- rel_imp_sobol
        }
        
        # ======================
        # Method 3: Shapley value–based variance attribution
        # ======================
        if (method %in% c("all", "shapley")) {
            # Estimate Shapley effects via random permutations and Monte Carlo estimates of V(S)=Var(E[Y|X_S])
            set.seed(123)
            n_perm <- 200     # number of permutations
            n_outer <- 400    # number of S-samples
            n_inner <- 200    # inner MC for conditional expectation
            
            samp <- function(x, n) sample(x, n, replace = TRUE)
            
            var_cond <- function(cols){  # cols: indices in {1,2,3}
                if (length(cols) == 0){
                    return(0) # Var(E[Y|empty]) = 0 (E[Y] is constant)
                }
                # draw outer samples of X_S from empirical
                XS <- cbind(samp(df$a, n_outer), samp(df$b, n_outer), samp(df$c, n_outer))[, cols, drop=FALSE]
                # for each outer sample, average f over inner draws of complement variables
                Ey_given_S <- numeric(n_outer)
                comp <- setdiff(1:3, cols)
                for (k in 1:n_outer){
                    # build matrices for inner draws
                    Ai <- cbind(samp(df$a, n_inner), samp(df$b, n_inner), samp(df$c, n_inner))
                    # overwrite columns in S with the fixed outer sample value
                    Ai[, cols] <- matrix(rep(XS[k, ], each=n_inner), ncol=length(cols))
                    Ey_given_S[k] <- mean(smadi_func(Ai[,1], Ai[,2], Ai[,3]))
                }
                stats::var(Ey_given_S)
            }
            
            # Precompute V(S) for all subsets to speed up
            V_empty <- 0
            V_a <- var_cond(1); V_b <- var_cond(2); V_c <- var_cond(3)
            V_ab <- var_cond(c(1,2)); V_ac <- var_cond(c(1,3)); V_bc <- var_cond(c(2,3))
            V_abc <- var_cond(c(1,2,3))
            
            # Shapley via permutations
            shap <- c(0,0,0)
            for (t in 1:n_perm){
                perm <- sample(1:3, 3, replace = FALSE)
                Sset <- integer(0)
                V_S <- V_empty
                for (j in 1:3){
                    i <- perm[j]
                    Snext <- sort(c(Sset, i))
                    # lookup V(Snext)
                    V_Snext <- switch(paste(Snext, collapse=""),
                                      "1"=V_a, "2"=V_b, "3"=V_c,
                                      "12"=V_ab, "13"=V_ac, "23"=V_bc,
                                      "123"=V_abc, V_empty)
                    shap[i] <- shap[i] + (V_Snext - V_S)
                    Sset <- Snext; V_S <- V_Snext
                }
            }
            shap <- shap / n_perm
            # normalize to sum to 1 for relative importance
            total_shap <- sum(shap)
            rel_imp_shapley <- if (total_shap > 0) shap/total_shap else c(NA,NA,NA)
            
            results$shapley <- rel_imp_shapley
        }
        
        # Return based on method requested
        if (method == "all") {
            return(results)
        } else {
            return(results[[method]])
        }
        
    } else {
        # ======================
        # Fallback "fast" method when data are too sparse
        # Use gradient-at-mean diagonal approximation (no covariances)
        # ======================
        if (method %in% c("sobol", "shapley")) {
            warning("Insufficient data for ", method, " method. Using fallback Taylor approximation.")
        }
        
        smadi_func = function(a, b, c) {
            log(a * b / c + 1) / log(40)
        }
        df2 <- subset(df, is.finite(a) & is.finite(b) & is.finite(c) & c > 0)
        if (nrow(df2) > 2){
            abar <- mean(df2$a); bbar <- mean(df2$b); cbar <- mean(df2$c)
            den  <- log(40) * (1 + (abar*bbar/cbar))
            g    <- c( bbar/(cbar*den),
                       abar/(cbar*den),
                      -abar*bbar/(cbar^2*den) )
            v    <- stats::var(df2[, c("a","b","c")], use="complete.obs")
            diagv <- if (all(is.finite(v))) diag(v) else c(var(df2$a), var(df2$b), var(df2$c))
            contribs <- (g^2) * diagv
            total <- sum(contribs)
            if (total > 0){
                fallback_result <- c(contribs[1]/total, contribs[2]/total, contribs[3]/total)
                if (method == "all") {
                    return(list(taylor = fallback_result, sobol = c(NA,NA,NA), shapley = c(NA,NA,NA)))
                } else {
                    return(fallback_result)
                }
            } else {
                if (method == "all") {
                    return(list(taylor = c(NA,NA,NA), sobol = c(NA,NA,NA), shapley = c(NA,NA,NA)))
                } else {
                    return(c(NA, NA, NA))
                }
            }
        } else {
            if (method == "all") {
                return(list(taylor = c(NA,NA,NA), sobol = c(NA,NA,NA), shapley = c(NA,NA,NA)))
            } else {
                return(c(NA, NA, NA))
            }
        }
    }
}
