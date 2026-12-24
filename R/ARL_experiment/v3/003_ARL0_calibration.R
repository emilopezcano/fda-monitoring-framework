########################################################
# Unconditional ARL0 calibration (v2)
# Source after 001_ARL_setup.R and 002_ARL_functions.R.
########################################################


########################################################
# 1. Summarise candidate alpha values
########################################################

summarise_alpha_grid <- function(raw, target_ARL) {
  
  alphas <- sort(unique(raw$alpha))
  
  pilot <- do.call(rbind, lapply(alphas, function(a) {
    
    d <- raw[raw$alpha == a, , drop = FALSE]
    
    data.frame(
      alpha = a,
      target_ARL = target_ARL,
      summarise_rl(d)
    )
    
  }))
  
  rownames(pilot) <- NULL
  
  pilot
}


########################################################
# 2. Calibrate alpha for a target ARL0
########################################################

arl_initial_calibration <- function(cfg, files) {
  
  ## Candidate alpha values
  grid <- sort(unique(as.numeric(cfg$alpha_grid)))
  
  stopifnot(
    length(grid) >= 2L,
    all(is.finite(grid) & grid > 0 & grid < 1)
  )
  
  ## Numerical search parameters
  pilot_tol <- 0.01
  max_refinements <- 12L
  
  ## Configuration for checking previous results
  settings <- list(
    version = 2L,
    signature = arl_cache_signature(cfg),
    target_ARL = cfg$target_ARL,
    M = cfg$mc_calibration,
    seed = cfg$seed_calibration,
    alpha_grid = grid,
    pilot_tolerance = pilot_tol,
    max_refinements = max_refinements
  )
  
  ## Identify uncensored candidates within tolerance
  eligible_rows <- function(pilot) {
    
    which(
      pilot$n_censored == 0L &
        is.finite(pilot$ARL) &
        abs(pilot$ARL - cfg$target_ARL) /
        cfg$target_ARL <= pilot_tol
    )
    
  }
  
  
  ######################################################
  # 3. Reuse compatible calibration
  ######################################################
  
  if (isTRUE(cfg$reuse_results) &&
      file.exists(files$calibration)) {
    
    previous <- readRDS(files$calibration)
    
    if (identical(previous$settings, settings) &&
        length(previous$alpha_star) == 1L &&
        is.finite(previous$alpha_star) &&
        previous$alpha_star >= min(grid) &&
        previous$alpha_star < 1 &&
        length(previous$ARL0) == 1L &&
        is.finite(previous$ARL0) &&
        abs(previous$ARL0 - cfg$target_ARL) /
        cfg$target_ARL <= pilot_tol) {
      
      cat(
        "Reusing calibration:",
        cfg$job_id,
        "\n"
      )
      
      print(
        data.frame(
          alpha = previous$alpha_star,
          target_ARL = cfg$target_ARL,
          ARL = previous$ARL0,
          selected = TRUE
        ),
        row.names = FALSE
      )
      
      return(previous)
      
    }
    
  }
  
  
  ######################################################
  # 4. Simulate clean Phase I and IC Phase II once
  ######################################################
  
  cat(
    "--- ARL0 calibration:", cfg$job_id,
    "| target =", cfg$target_ARL, "---\n"
  )
  
  start <- Sys.time()
  
  ## Generate common bootstrap and monitoring data
  ## without contamination and outlier removal
  cache <- simulate_arl_cache(
    cfg = cfg,
    M = cfg$mc_calibration,
    seed = cfg$seed_calibration,
    alpha_min = min(grid),
    shift = 0
  )
  
  ## Evaluate the initial alpha grid
  raw <- evaluate_arl_cache(
    cache,
    grid,
    cfg
  )
  
  ## Summarise candidate ARLs
  pilot <- summarise_alpha_grid(
    raw,
    cfg$target_ARL
  )
  
  
  ######################################################
  # 5. Extend upper alpha bound if necessary
  ######################################################
  
  ## Restricted means are used only for tuning
  for (j in seq_len(4L)) {
    
    ## Stop if a suitable candidate already exists
    if (length(eligible_rows(pilot)) > 0L) {
      break
    }
    
    has_lower_mean <- any(
      pilot$ARL_restricted < cfg$target_ARL |
        (
          pilot$ARL_restricted == cfg$target_ARL &
            pilot$n_censored == 0L
        )
    )
    
    if (has_lower_mean) {
      break
    }
    
    ## Extend upper alpha bound
    upper <- max(pilot$alpha)
    
    next_alpha <- min(
      upper * 1.5,
      1 - 1e-8
    )
    
    if (next_alpha <= upper) {
      break
    }
    
    ## Evaluate using the same simulated charts
    raw <- rbind(
      raw,
      evaluate_arl_cache(
        cache,
        next_alpha,
        cfg
      )
    )
    
    pilot <- summarise_alpha_grid(
      raw,
      cfg$target_ARL
    )
    
  }
  
  
  ######################################################
  # 6. Refine alpha using the same simulated charts
  ######################################################
  
  for (j in seq_len(max_refinements)) {
    
    ## Stop if an uncensored candidate meets tolerance
    if (length(eligible_rows(pilot)) > 0L) {
      break
    }
    
    ## Lower alpha values:
    ## restricted ARL above the target
    lower <- pilot$alpha[
      pilot$ARL_restricted > cfg$target_ARL |
        (
          pilot$ARL_restricted == cfg$target_ARL &
            pilot$n_censored > 0L
        )
    ]
    
    ## Upper alpha values:
    ## restricted ARL below the target
    upper <- pilot$alpha[
      pilot$ARL_restricted < cfg$target_ARL
    ]
    
    ## Check that a valid interval exists
    if (!length(lower) || !length(upper)) {
      break
    }
    
    lo <- max(lower)
    
    hi <- min(upper)
    
    if (hi <= lo || (hi - lo) <= 1e-8 * hi) {
      break
    }
    
    ## Bisection on the log-alpha scale
    a <- exp(
      (log(lo) + log(hi)) / 2
    )
    
    ## Avoid evaluating an existing alpha
    if (any(abs(pilot$alpha - a) <= 1e-12 * a)) {
      break
    }
    
    ## Evaluate the new alpha
    ## No new bootstrap or monitoring simulation
    raw <- rbind(
      raw,
      evaluate_arl_cache(
        cache,
        a,
        cfg
      )
    )
    
    ## Update candidate ARLs
    pilot <- summarise_alpha_grid(
      raw,
      cfg$target_ARL
    )
    
  }
  
  
  ######################################################
  # 7. Select alpha_star
  ######################################################
  
  ## Identify uncensored candidates within tolerance
  eligible <- eligible_rows(pilot)
  
  pilot$selected <- FALSE
  
  if (length(eligible) > 0L) {
    
    ## Select the ARL closest to the target
    k <- eligible[
      which.min(
        abs(pilot$ARL[eligible] - cfg$target_ARL)
      )
    ]
    
    pilot$selected[k] <- TRUE
    
  }
  
  ## Print calibration results
  print(
    pilot[, c(
      "alpha",
      "target_ARL",
      "ARL",
      "selected"
    )],
    row.names = FALSE
  )
  
  ## Check whether a suitable alpha was found
  if (!length(eligible)) {
    
    stop(
      "No uncensored pilot ARL met the 1% numerical tolerance. ",
      "Review alpha_grid, max_RL and the refinement limit. ",
      "No new calibration was saved."
    )
    
  }
  
  ## Selected alpha and pilot ARL0
  alpha_star <- pilot$alpha[k]
  
  ARL0 <- pilot$ARL[k]
  
  
  ######################################################
  # 8. Save selected calibration
  ######################################################
  
  calibration <- list(
    
    settings = settings,
    
    alpha_star = alpha_star,
    
    ARL0 = ARL0
    
  )
  
  ## Save RDS
  saveRDS(
    calibration,
    files$calibration
  )
  
  ## Print final calibration results
  cat(
    "alpha_star =",
    format(alpha_star, digits = 10),
    "\n",
    "Pilot ARL0 =",
    ARL0,
    "\n",
    "Calibration time:",
    format(
      Sys.time() - start,
      digits = 3
    ),
    "\n",
    sep = " "
  )
  
  calibration
  
}


########################################################
# 9. Execute calibration
########################################################

calibration <- arl_initial_calibration(
  cfg,
  files
)

alpha_star <- calibration$alpha_star