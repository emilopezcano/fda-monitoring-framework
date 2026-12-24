########################################################
# Save and read the final ARL1 table (v2)
# Only one CSV and one calibration RDS per experiment.
########################################################


########################################################
# 1. Read and validate calibration
########################################################

if (!file.exists(files$calibration)) {
  stop("Run 003_ARL0_calibration.R first.")
}

calibration <- readRDS(files$calibration)

expected_calibration <- list(
  version = 3L,
  signature = arl_cache_signature(cfg),
  target_ARL = cfg$target_ARL,
  M = cfg$mc_calibration,
  seed = cfg$seed_calibration,
  alpha_grid = sort(unique(as.numeric(cfg$alpha_grid))),
  pilot_tolerance = cfg$pilot_tolerance,
  fallback_tolerance = cfg$fallback_tolerance,
  max_refinements = cfg$max_refinements
)

if (!identical(calibration$settings, expected_calibration)) {
  stop("Incompatible calibration. Run 003_ARL0_calibration.R.")
}

alpha_star <- calibration$alpha_star

stopifnot(
  length(alpha_star) == 1L,
  is.finite(alpha_star),
  alpha_star > 0,
  alpha_star < 1,
  length(calibration$ARL0) == 1L,
  is.finite(calibration$ARL0),
  abs(calibration$ARL0 - cfg$target_ARL) /
    cfg$target_ARL <= cfg$fallback_tolerance
)


########################################################
# 2. Expected simulation settings and columns
########################################################

expected_simulation <- list(
  version = 3L,
  calibration_settings = calibration$settings,
  alpha_star = alpha_star,
  M = cfg$mc_ARL1,
  shifts = cfg$shifts,
  shift_name = cfg$shift_name,
  seeds = cfg$seeds
)

expected_columns <- c(
  cfg$shift_name,
  "alpha_star",
  "M",
  "ARL",
  "ARL_restricted",
  "n_censored",
  "SDRL",
  "MCSE"
)


########################################################
# 3. Use or read compatible ARL1 results
########################################################

if (isTRUE(arl_run$ARL1)) {
  
  if (!exists("tabla_ARL", inherits = FALSE) ||
      !exists("simulation_settings", inherits = FALSE) ||
      !identical(simulation_settings, expected_simulation)) {
    
    stop("Run 004_ARL1_simulation.R before saving results.")
    
  }
  
  ######################################################
  # Construct complete ARL1 table from summary_internal
  ######################################################
  
  if (!identical(names(tabla_ARL), expected_columns)) {
    
    if (!exists("summary_internal", inherits = FALSE) ||
        is.null(summary_internal)) {
      
      stop("Missing complete simulation summary. Run 004.")
      
    }
    
    expected_summary <- c(
      cfg$shift_name,
      "M",
      "ARL",
      "ARL_restricted",
      "n_censored",
      "SDRL",
      "MCSE"
    )
    
    stopifnot(
      
      identical(
        names(summary_internal),
        expected_summary
      ),
      
      nrow(summary_internal) == length(cfg$shifts),
      
      isTRUE(all.equal(
        summary_internal[[cfg$shift_name]],
        cfg$shifts,
        check.attributes = FALSE
      )),
      
      isTRUE(all.equal(
        tabla_ARL[[cfg$shift_name]],
        summary_internal[[cfg$shift_name]],
        check.attributes = FALSE
      )),
      
      isTRUE(all.equal(
        tabla_ARL$alpha_star,
        rep(alpha_star, length(cfg$shifts)),
        check.attributes = FALSE
      )),
      
      isTRUE(all.equal(
        tabla_ARL$ARL,
        summary_internal$ARL,
        check.attributes = FALSE
      ))
      
    )
    
    tabla_ARL <- data.frame(
      shift = summary_internal[[cfg$shift_name]],
      alpha_star = rep(alpha_star, length(cfg$shifts)),
      M = summary_internal$M,
      ARL = summary_internal$ARL,
      ARL_restricted = summary_internal$ARL_restricted,
      n_censored = summary_internal$n_censored,
      SDRL = summary_internal$SDRL,
      MCSE = summary_internal$MCSE
    )
    
    names(tabla_ARL)[1L] <- cfg$shift_name
    
  }
  
} else {
  
  if (!file.exists(files$simulation) ||
      !identical(
        calibration$simulation$settings,
        expected_simulation
      ) ||
      !identical(
        calibration$simulation$csv_md5,
        unname(tools::md5sum(files$simulation))
      )) {
    
    stop("Missing or incompatible simulation CSV. Enable ARL1.")
    
  }
  
  tabla_ARL <- read.csv(
    files$simulation,
    colClasses = "numeric"
  )
  
}


########################################################
# 4. Validate the final ARL1 table
########################################################

if (!identical(names(tabla_ARL), expected_columns)) {
  stop("Incomplete or incompatible ARL1 table. Run 004.")
}

stopifnot(
  
  length(cfg$shifts) > 0L,
  
  nrow(tabla_ARL) == length(cfg$shifts),
  
  all(cfg$shifts != 0),
  
  isTRUE(all.equal(
    tabla_ARL[[cfg$shift_name]],
    cfg$shifts,
    check.attributes = FALSE
  )),
  
  isTRUE(all.equal(
    tabla_ARL$alpha_star,
    rep(alpha_star, length(cfg$shifts)),
    check.attributes = FALSE
  )),
  
  all(vapply(tabla_ARL, is.numeric, logical(1))),
  
  all(tabla_ARL$M == cfg$mc_ARL1),
  
  all(is.finite(tabla_ARL$n_censored)),
  
  all(tabla_ARL$n_censored >= 0),
  
  all(tabla_ARL$n_censored <= tabla_ARL$M),
  
  all(
    tabla_ARL$n_censored ==
      as.integer(tabla_ARL$n_censored)
  ),
  
  all(is.finite(tabla_ARL$ARL_restricted)),
  
  all(
    tabla_ARL$ARL_restricted >= 1 &
      tabla_ARL$ARL_restricted <= cfg$max_RL
  ),
  
  all(
    is.na(tabla_ARL$ARL) |
      (is.finite(tabla_ARL$ARL) & tabla_ARL$ARL >= 1)
  ),
  
  all(
    is.na(tabla_ARL$ARL) ==
      (tabla_ARL$n_censored > 0)
  )
  
)

uncensored <- tabla_ARL$n_censored == 0

stopifnot(
  
  all(is.finite(tabla_ARL$SDRL[uncensored])),
  
  all(tabla_ARL$SDRL[uncensored] >= 0),
  
  all(is.finite(tabla_ARL$MCSE[uncensored])),
  
  all(tabla_ARL$MCSE[uncensored] >= 0)
  
)


########################################################
# 5. Save ARL1 results and simulation metadata
########################################################

if (isTRUE(arl_run$ARL1)) {
  
  write.csv(
    tabla_ARL,
    files$simulation,
    row.names = FALSE
  )
  
  calibration$simulation <- list(
    settings = expected_simulation,
    csv_md5 = unname(tools::md5sum(files$simulation))
  )
  
  saveRDS(
    calibration,
    files$calibration
  )
  
}


########################################################
# 6. Display final results
########################################################

print(
  tabla_ARL,
  row.names = FALSE
)

cat(
  "Results:",
  files$simulation,
  "\n"
)

if (any(tabla_ARL$n_censored > 0)) {
  
  warning(
    "Some ARLs are censored (NA). Increase max_RL and rerun before reporting.",
    call. = FALSE
  )
  
}