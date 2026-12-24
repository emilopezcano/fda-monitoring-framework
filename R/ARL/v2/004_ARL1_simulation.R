########################################################
# ARL0 and ARL1 simulation at calibrated alpha_star (v2)
# Source after 001_ARL_setup.R and 002_ARL_functions.R.
########################################################


if (!file.exists(files$calibration)) {
  stop("Run 003_ARL0_calibration.R before ARL simulation.")
}

calibration <- readRDS(files$calibration)

settings <- calibration$settings

if (!identical(settings$version, 3L) ||
    !identical(settings$signature, arl_cache_signature(cfg)) ||
    !isTRUE(all.equal(settings$target_ARL, cfg$target_ARL)) ||
    !isTRUE(all.equal(settings$M, cfg$mc_calibration)) ||
    !isTRUE(all.equal(settings$seed, cfg$seed_calibration)) ||
    !identical(settings$alpha_grid,
               sort(unique(as.numeric(cfg$alpha_grid)))) ||
    !identical(settings$pilot_tolerance, cfg$pilot_tolerance) ||
    !identical(settings$fallback_tolerance, cfg$fallback_tolerance) ||
    !identical(settings$max_refinements, cfg$max_refinements)) {

  stop("Incompatible calibration. Run 003_ARL0_calibration.R again.")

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
    cfg$target_ARL <= settings$fallback_tolerance,
  all(cfg$shifts != 0),
  length(cfg$seeds) == length(cfg$shifts),
  !anyDuplicated(cfg$seeds),
  !anyDuplicated(cfg$shifts),
  !any(cfg$seeds == cfg$seed_calibration)
)

if (any(cfg$shifts != 0) && is.null(cfg$depth.mode)) {
  stop("Define the original depth.mode before ARL simulation.")
}



simulation_settings <- list(
  version = 3L,
  calibration_settings = calibration$settings,
  alpha_star = alpha_star,
  M = cfg$mc_ARL1,
  shifts = cfg$shifts,
  shift_name = cfg$shift_name,
  seeds = cfg$seeds
)

tabla_ARL <- data.frame(
  shift = cfg$shifts,
  alpha_star = rep(alpha_star, length(cfg$shifts)),
  ARL = rep(NA_real_, length(cfg$shifts))
)

names(tabla_ARL)[1L] <- cfg$shift_name

summary_internal <- NULL
simulation_reused <- FALSE


if (isTRUE(cfg$reuse_results) &&
    file.exists(files$simulation) &&
    identical(calibration$simulation$settings,
              simulation_settings) &&
    identical(calibration$simulation$csv_md5,
              unname(tools::md5sum(files$simulation)))) {

  previous <- read.csv(
    files$simulation,
    check.names = FALSE, colClasses = "numeric"
  )

  if (identical(names(previous), names(tabla_ARL)) &&
      nrow(previous) == nrow(tabla_ARL) &&
      isTRUE(all.equal(previous[[cfg$shift_name]], cfg$shifts,
                       check.attributes = FALSE)) &&
      isTRUE(all.equal(previous$alpha_star, tabla_ARL$alpha_star,
                       check.attributes = FALSE)) &&
      is.numeric(previous$ARL) &&
      all(is.na(previous$ARL) |
            (is.finite(previous$ARL) & previous$ARL >= 1))) {

    tabla_ARL <- previous
    simulation_reused <- TRUE

    message("Reusing compatible simulation: ", cfg$job_id)

    if (anyNA(tabla_ARL$ARL)) {
      warning("Saved results contain censored ARL estimates (NA).")
    }

  }

}



if (!simulation_reused) {

  cat(
    "--- ARL simulation:", cfg$job_id,
    "| target ARL0 =", cfg$target_ARL,
    "| alpha_star =", format(alpha_star, digits = 10),
    "---\n"
  )

  start0 <- Sys.time()

  summaries <- vector("list", length(cfg$shifts))

  for (i in seq_along(cfg$shifts)) {

    shift <- cfg$shifts[i]

    start <- Sys.time()

    cat(
      "[", format(start, "%H:%M"),
      "] Running simulation for ",
      cfg$shift_name, " = ", shift, "\n",
      sep = ""
    )

    raw_shift <- foreach(
      g = seq_len(cfg$mc_ARL1),
      .combine = rbind,
      .packages = c("fda", "fda.usc", "fdahotelling", "qcr"),
      .options.RNG = cfg$seeds[i],
      .errorhandling = "stop",
      .export = c(
        "func.sim.set", "fda_stats_pkg",
        "arl_generator", "arl_sample", "arl_phase1",
        "stat_arl", "bootstrap_arl", "arl_ucl",
        "arl_monitor_records", "arl_first_crossing",
        "arl_one_chart"
      )
    ) %dorng% {

      chart <- arl_one_chart(
        cfg = cfg,
        alpha_min = alpha_star,
        shift = shift
      )

    
      UCL <- arl_ucl(
        chart$boot,
        alpha_star
      )


      arl_first_crossing(
        chart$records,
        UCL
      )

    }

    z <- summarise_rl(raw_shift)

    tabla_ARL$ARL[i] <- z$ARL

    summaries[[i]] <- cbind(
      shift = shift,
      z
    )

    if (z$n_censored > 0L) {

      warning(
        cfg$shift_name, " = ", shift, ": ",
        z$n_censored, " censored runs. ARL reported as NA. ",
        "Review max_RL before reporting this result.",
        call. = FALSE
      )

    }

    cat(
      "\t",
      format(Sys.time() - start, digits = 3),
      "\n"
    )

  }

  summary_internal <- do.call(rbind, summaries)

  names(summary_internal)[1L] <- cfg$shift_name

  cat(
    "END ARL simulation | ",
    format(Sys.time() - start0, digits = 3),
    "\n",
    sep = ""
  )

}

print(tabla_ARL, row.names = FALSE)
