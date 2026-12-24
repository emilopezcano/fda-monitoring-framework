########################################################
# Unconditional ARL0 calibration (v2)
# Source after 001_ARL_setup.R and 002_ARL_functions.R.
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



arl_initial_calibration <- function(cfg, files) {

  ## Candidate alpha values
  grid <- sort(unique(as.numeric(cfg$alpha_grid)))

  stopifnot(
    length(grid) >= 2L,
    all(is.finite(grid) & grid > 0 & grid < 1)
  )

  ## Numerical search parameters
  pilot_tol <- cfg$pilot_tolerance
  fallback_tol <- cfg$fallback_tolerance
  max_refinements <- cfg$max_refinements

  ## Configuration used to check previous results
  settings <- list(
    version = 3L,
    signature = arl_cache_signature(cfg),
    target_ARL = cfg$target_ARL,
    M = cfg$mc_calibration,
    seed = cfg$seed_calibration,
    alpha_grid = grid,
    pilot_tolerance = pilot_tol,
    fallback_tolerance = fallback_tol,
    max_refinements = max_refinements
  )

  ## A usable pilot candidate must be uncensored and within tolerance
  eligible_rows <- function(pilot, tolerance = pilot_tol) {

    which(
      pilot$n_censored == 0L &
        is.finite(pilot$ARL) &
        abs(pilot$ARL - cfg$target_ARL) / cfg$target_ARL <= tolerance
    )

  }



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
        abs(previous$ARL0 - cfg$target_ARL) / cfg$target_ARL <= fallback_tol) {

      cat("Reusing calibration:", cfg$job_id, "\n")

      print(
        data.frame(
          alpha = previous$alpha_star,
          target_ARL = cfg$target_ARL,
          ARL = previous$ARL0,
          selected = TRUE
        ),
        row.names = FALSE
      )

      if (abs(previous$ARL0 - cfg$target_ARL) / cfg$target_ARL > pilot_tol) {
        message("Reused calibration met the alternative tolerance of ",
                100 * fallback_tol, "%.")
      }

      return(previous)

    }

  }



  cat(
    "--- ARL0 calibration:", cfg$job_id,
    "| target =", cfg$target_ARL, "---\n"
  )

  start <- Sys.time()

  ## Common bootstrap and monitoring data, kept in memory
  cache <- simulate_arl_cache(
    cfg = cfg,
    M = cfg$mc_calibration,
    seed = cfg$seed_calibration,
    alpha_min = min(grid),
    shift = 0
  )

  ## Evaluate initial alpha grid
  raw <- evaluate_arl_cache(cache, grid, cfg)

  pilot <- summarise_alpha_grid(raw, cfg$target_ARL)




  ## Restricted means are only a tuning proxy.
  ## A censored mean equal to the target is not sufficient.
  for (j in seq_len(4L)) {

    if (length(eligible_rows(pilot)) > 0L) break

    has_lower_mean <- any(
      pilot$ARL_restricted < cfg$target_ARL |
        (pilot$ARL_restricted == cfg$target_ARL &
           pilot$n_censored == 0L)
    )

    if (has_lower_mean) break

    upper <- max(pilot$alpha)
    next_alpha <- min(upper * 1.5, 1 - 1e-8)

    if (next_alpha <= upper) break

    raw <- rbind(
      raw,
      evaluate_arl_cache(cache, next_alpha, cfg)
    )

    pilot <- summarise_alpha_grid(raw, cfg$target_ARL)

  }



  for (j in seq_len(max_refinements)) {

 
    if (length(eligible_rows(pilot)) > 0L) break

 
    lower <- pilot$alpha[
      pilot$ARL_restricted > cfg$target_ARL |
        (pilot$ARL_restricted == cfg$target_ARL &
           pilot$n_censored > 0L)
    ]

    upper <- pilot$alpha[
      pilot$ARL_restricted < cfg$target_ARL
    ]

    if (!length(lower) || !length(upper)) break

    lo <- max(lower)
    hi <- min(upper)

    if (hi <= lo || (hi - lo) <= 1e-8 * hi) break

    ## Bisection on the log-alpha scale
    a <- exp((log(lo) + log(hi)) / 2)

    if (any(abs(pilot$alpha - a) <= 1e-12 * a)) break

 
    raw <- rbind(
      raw,
      evaluate_arl_cache(cache, a, cfg)
    )

    pilot <- summarise_alpha_grid(raw, cfg$target_ARL)

  }


  eligible <- eligible_rows(pilot)
  if (!length(eligible)) {
    eligible <- eligible_rows(pilot, tolerance = fallback_tol)
  }

  pilot$selected <- FALSE

  if (length(eligible) > 0L) {

  
    k <- eligible[which.min(
      abs(pilot$ARL[eligible] - cfg$target_ARL)
    )]

    pilot$selected[k] <- TRUE

  }

  print(
    pilot[, c("alpha", "target_ARL", "ARL", "selected")],
    row.names = FALSE
  )

  if (!length(eligible)) {

    stop(
      "No uncensored pilot ARL met the alternative tolerance of ",
      100 * fallback_tol, "%. ",
      "Review the alpha grid, max_RL, and refinement limit. ",
      "No new calibration was saved."
    )

  }

  alpha_star <- pilot$alpha[k]
  ARL0 <- pilot$ARL[k]

  if (abs(ARL0 - cfg$target_ARL) / cfg$target_ARL > pilot_tol) {
    message("Preferred tolerance not reached; using the alternative tolerance of ",
            100 * fallback_tol, "%.")
  }




calibration <- list(
  settings = settings,
  alpha_star = alpha_star,
  ARL0 = ARL0,
  pilot_summary = pilot
)

saveRDS(calibration, files$calibration)

cat(
  "alpha_star =", format(alpha_star, digits = 10), "\n",
  "Pilot ARL0 =", ARL0, "\n",
  "Calibration time:",
  format(Sys.time() - start, digits = 3), "\n"
)

calibration
}




calibration <- arl_initial_calibration(cfg, files)

alpha_star <- calibration$alpha_star
