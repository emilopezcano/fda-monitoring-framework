########################################################
# ARL1 simulation at the validated alpha_star (v3)
# Source after 001_ARL_setup.R and 002_ARL_functions.R.
# Requires successful 004_ARL0_validation.R.
########################################################

## 1. Load the accepted alpha_star for this experiment
if (!file.exists(files$validation)) {
  stop("Run 004_ARL0_validation.R before ARL1 simulation.")
}
validated <- readRDS(files$validation)

if (!identical(validated$signature, arl_cache_signature(cfg)) ||
    !isTRUE(all.equal(validated$target_ARL, cfg$target_ARL)) ||
    !isTRUE(all.equal(validated$settings$M, cfg$mc_validation)) ||
    !isTRUE(all.equal(validated$settings$tolerance, cfg$validation_tolerance)) ||
    !isTRUE(all.equal(validated$settings$seed, cfg$seed_validation)) ||
    !isTRUE(validated$accepted) ||
    !isTRUE(validated$summary$accepted)) {
  stop("Missing or incompatible accepted ARL0 validation.")
}
alpha_star <- validated$alpha_star
stopifnot(length(alpha_star) == 1L, is.finite(alpha_star),
          alpha_star > 0, alpha_star < 1,
          length(cfg$seeds) == length(cfg$shifts),
          !anyDuplicated(cfg$seeds), !anyDuplicated(cfg$shifts),
          !any(cfg$seeds %in% vapply(validated$attempts,
                                     function(x) x$seed, numeric(1))))

if (any(cfg$shifts != 0) && is.null(cfg$depth.mode)) {
  stop("Define the original depth.mode before simulating contaminated Phase I.")
}

## 2. Original monitoring design
## shift = 0 : clean Phase I and IC monitoring (independent ARL0 check).
## shift != 0: 5% contamination with SAME shift as Phase II,
##             then depth-based cleaning; both bootstrap samples
##             come from the cleaned Phase I reference.
## Optional additional diagnostic: IC monitoring after contaminated
## Phase I, using the SAME cleaned sample and UCL as the ARL1 run.
## This does not recalibrate alpha_star after contamination.

## Leave diagnostics off for ordinary ARL1 to reduce computational cost.
## Set cfg$K_diag_ARL1 explicitly if marginal signal probabilities
## are required for these scenarios.
K_diag_ARL1 <- if (is.null(cfg$K_diag_ARL1)) 0L else cfg$K_diag_ARL1
stopifnot(length(K_diag_ARL1) == 1L, is.finite(K_diag_ARL1),
          K_diag_ARL1 >= 0L, K_diag_ARL1 == as.integer(K_diag_ARL1))

simulation_settings <- list(
  version = 1L, signature = arl_cache_signature(cfg),
  target_ARL = cfg$target_ARL, alpha_star = alpha_star,
  M = cfg$mc_ARL1, shifts = cfg$shifts, shift_name = cfg$shift_name,
  seeds = cfg$seeds, K_diag_ARL1 = K_diag_ARL1,
  diagnose_contaminated_ARL0 = cfg$diagnose_contaminated_ARL0
)

simulation <- list(
  settings = simulation_settings,
  signature = arl_cache_signature(cfg),
  target_ARL = cfg$target_ARL, alpha_star = alpha_star,
  validation_summary = validated$summary,
  completed = rep(FALSE, length(cfg$shifts)),
  by_shift = vector("list", length(cfg$shifts)),
  raw = NULL, summary = NULL, contaminated_ARL0 = NULL
)

## 3. Resume an interrupted simulation only with matching settings
if (isTRUE(cfg$reuse_results)) {
  for (pfile in c(files$simulation, files$progress)) {
    if (file.exists(pfile)) {
      old_sim <- readRDS(pfile)
      if (identical(old_sim$settings, simulation_settings)) {
        simulation <- old_sim
        message("Reusing results from: ", pfile)
        break
      }
    }
  }
}

## 4. One chart: reuse the cleaned Phase I and bootstrap UCL
## for both shifted monitoring and optional IC diagnostic.
arl_one_shift <- function(cfg, g, shift, alpha_star, K_diag_ARL1) {
  phase1 <- arl_phase1(cfg, contamination_shift = shift)
  calibrado <- phase1$calibrado

  boot_estadistico <- bootstrap_arl(
    calibrado, cfg$n2, cfg$B, cfg$smo, cfg$h, cfg$tol, cfg$statistic
  )
  UCL <- arl_ucl(boot_estadistico, alpha_star)

  monitoring_shifts <- shift
  if (shift != 0 && isTRUE(cfg$diagnose_contaminated_ARL0)) {
    monitoring_shifts <- c(shift, 0)
  }

  do.call(rbind, lapply(monitoring_shifts, function(mshift) {
    generator <- arl_generator(cfg, mshift)
    d <- run_lengths(calibrado, generator, cfg$n2, UCL,
                     cfg$max_RL, cfg$statistic, cfg$h, cfg$tol)
    n_signal <- if (K_diag_ARL1 > 0L) {
      sum(arl_diagnostic(calibrado, generator, cfg, K_diag_ARL1) > UCL)
    } else NA_integer_

    data.frame(
      g = g,
      shift = shift,
      alpha = alpha_star,
      UCL = UCL,
      RL = d$RL,
      event = d$event,
      B_valid = length(boot_estadistico),
      n1_initial = phase1$n1_initial,
      n1_boot = phase1$n1_boot,
      n_out = phase1$n_out,
      n_removed = phase1$n_removed,
      n_contaminated_remaining = phase1$n_contaminated_remaining,
      contamination_shift = shift,
      monitoring_shift = mshift,
      kind = if (shift == 0) "ARL0_clean" else if (mshift == 0) {
        "ARL0_contaminated"
      } else "ARL1",
      n_diag = K_diag_ARL1,
      n_signal = n_signal,
      stringsAsFactors = FALSE
    )
  }))
}

## 5. Original structure: one loop per delta / eta,
## one parallel Monte Carlo replication per chart.
cat("--- ARL simulation:", cfg$job_id,
    "| target ARL0 =", cfg$target_ARL,
    "| alpha_star =", format(alpha_star, digits = 10), "---\n")
start0 <- Sys.time()

for (i in seq_along(cfg$shifts)) {

  if (isTRUE(simulation$completed[i])) next
  shift <- cfg$shifts[i]
  start <- Sys.time()

  cat("[", format(start, "%H:%M"), "] Running ",
      cfg$shift_name, " = ", shift, "\n", sep = "")

  raw_shift <- foreach(
    g = seq_len(cfg$mc_ARL1),
    .combine = rbind,
    .packages = c("fda", "fda.usc", "fdahotelling", "qcr"),
    .options.RNG = cfg$seeds[i],
    .errorhandling = "stop",
    .export = c(
      "func.sim.set", "fda_stats_pkg",
      "arl_mean", "arl_generator", "arl_sample", "arl_phase1",
      "stat_arl", "bootstrap_arl", "arl_ucl",
      "arl_monitor_records", "arl_first_crossing", "run_lengths",
      "arl_diagnostic", "arl_one_shift"
    )
  ) %dorng% {
    arl_one_shift(cfg, g, shift, alpha_star, K_diag_ARL1)
  }

  simulation$by_shift[[i]] <- raw_shift
  simulation$completed[i] <- TRUE
  saveRDS(simulation, files$progress)

  cat("\t", format(Sys.time() - start, digits = 3), "\n")
}

## 6. Consolidate results by experiment, shift and monitoring status
raw <- do.call(rbind, simulation$by_shift)
raw$scenario <- cfg$scenario
raw$statistic <- cfg$statistic
raw$method <- cfg$method
raw$n1 <- cfg$n1
raw$n2 <- cfg$n2
raw$target_ARL <- cfg$target_ARL
raw[[cfg$shift_name]] <- raw$shift

summary <- do.call(rbind, lapply(
  split(raw, interaction(raw$shift, raw$kind, drop = TRUE)),
  function(d) {
    z <- summarise_rl(d)
    ## FAR is meaningful only for IC monitoring; keep a separate
    ## signal_probability column when Phase II is out of control.
    z$signal_probability <- z$FAR
    if (d$monitoring_shift[1L] != 0) {
      z$FAR <- z$SE_FAR <- z$CI_FAR_lower <- z$CI_FAR_upper <-
        z$inverse_FAR <- z$ARL_FAR_product <- NA_real_
    }
    data.frame(
      scenario = cfg$scenario, statistic = cfg$statistic,
      method = cfg$method, n1 = cfg$n1, n2 = cfg$n2,
      target_ARL = cfg$target_ARL, alpha_star = alpha_star,
      shift = d$shift[1L],
      contamination_shift = d$contamination_shift[1L],
      monitoring_shift = d$monitoring_shift[1L],
      kind = d$kind[1L],
      mean_n1_boot = mean(d$n1_boot),
      mean_n_removed = mean(d$n_removed),
      mean_n_contaminated_remaining = mean(d$n_contaminated_remaining),
      z
    )
  }
))
summary[[cfg$shift_name]] <- summary$shift
summary <- summary[order(summary$shift, summary$kind), , drop = FALSE]
rownames(summary) <- NULL

## Keep sensitivity analysis separate from the main ARL0/ARL1 table.
simulation$raw <- raw
simulation$summary <- subset(summary, kind != "ARL0_contaminated")
simulation$contaminated_ARL0 <- subset(summary, kind == "ARL0_contaminated")
simulation$summary_all <- summary

## Independent zero-shift estimate is a check, not used to retune alpha.
## A discrepancy can reflect Monte Carlo variation or selection in
## repeated validation. Report it even if outside the target band.
zero <- subset(simulation$summary, kind == "ARL0_clean")
if (nrow(zero) && (anyNA(zero$ARL) ||
    any(abs(zero$ARL - cfg$target_ARL) / cfg$target_ARL >
        cfg$validation_tolerance))) {
  warning("Independent zero-shift check is censored or outside target tolerance; report and investigate.")
}

## 7. Save final output
saveRDS(simulation, files$simulation)
write.csv(simulation$summary,
          file.path(paths[["simulation"]], "ARL_results.csv"),
          row.names = FALSE)
if (nrow(simulation$contaminated_ARL0)) {
  write.csv(simulation$contaminated_ARL0,
            file.path(paths[["simulation"]], "ARL0_contaminated.csv"),
            row.names = FALSE)
}
if (file.exists(files$progress)) unlink(files$progress)

print(simulation$summary)
cat("END ARL simulation | ",
    format(Sys.time() - start0, digits = 3), "\n", sep = "")
