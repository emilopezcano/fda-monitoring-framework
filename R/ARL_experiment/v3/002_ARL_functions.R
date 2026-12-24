########################################################
# Common functions for ARL experiments (v3)
# Source AFTER 001_ARL_setup.R.
# Original smoothed two-sample bootstrap; fixed Phase I
# reference and UCL during each Phase II monitoring run.
########################################################

## 1. Functional data generators

arl_mean <- function(cfg, shift = 0) {
  stopifnot(length(shift) == 1L, is.finite(shift))
  if (cfg$scenario_type == "1") {
    return(cfg$mu0 + shift)
  }
  if (cfg$scenario_type == "2") {
    return((1 - shift) * cfg$mu0 +
             shift * 30 * cfg$tt^(3 / 2) * (1 - cfg$tt))
  }
  stop("Unknown scenario type.")
}

arl_generator <- function(cfg, shift = 0) {
  func.sim.set(
    t = cfg$tt,
    var.teor = cfg$var.teor,
    trend.teor = arl_mean(cfg, shift),
    corr.teor = cfg$corr.teor,
    rho = cfg$rho
  )
}

arl_sample <- function(generator, n, p) {
  X <- t(generator(n))
  if (!is.matrix(X) || nrow(X) != n || ncol(X) != p ||
      any(!is.finite(X))) stop("Invalid simulated functional sample.")
  X
}

## 2. Phase I calibration sample and outlier removal
## contamination_shift = 0: clean reference; NO outlier removal.
## contamination_shift != 0: original 5% contamination and depth cleaning.

arl_phase1 <- function(cfg, contamination_shift = 0) {
  stopifnot(length(contamination_shift) == 1L,
            is.finite(contamination_shift),
            cfg$eps > 0, cfg$eps < 1)
  f0 <- arl_generator(cfg, 0)
  p <- length(cfg$tt)
  n_out <- 0L
  n_removed <- 0L
  n_contaminated_remaining <- 0L

  if (contamination_shift == 0) {
    calibrado <- arl_sample(f0, cfg$n1, p)
  } else {
    f1 <- arl_generator(cfg, contamination_shift)
    n_out <- max(1L, ceiling(cfg$eps * cfg$n1))
    if (n_out >= cfg$n1) stop("Too many contaminated curves.")

    calibrado <- rbind(
      arl_sample(f0, cfg$n1 - n_out, p),
      arl_sample(f1, n_out, p)
    )

    # Preserve the original random permutation.
    contaminated <- c(rep(FALSE, cfg$n1 - n_out), rep(TRUE, n_out))
    ind <- sample.int(nrow(calibrado))
    calibrado <- calibrado[ind, , drop = FALSE]
    contaminated <- contaminated[ind]

    if (is.null(cfg$depth.mode)) {
      stop("Define the original depth.mode in 001_ARL_setup.R.")
    }
    fdchart <- fdqcd(as.data.frame(calibrado))
    fddep <- fdqcs.depth(
      fdchart, depth = cfg$depth.mode,
      nb = cfg$depth_nb, plot = FALSE, ns = cfg$depth_ns
    )

    out <- fddep$out
    if (length(out) > 0L) {
      if (!is.numeric(out) || anyNA(out) ||
          any(out != as.integer(out)) ||
          any(out < 1L | out > nrow(calibrado))) {
        stop("Unexpected outlier indices returned by fdqcs.depth().")
      }
      out <- unique(as.integer(out))
      n_removed <- length(out)
      calibrado <- calibrado[-out, , drop = FALSE]
      contaminated <- contaminated[-out]
    }
    n_contaminated_remaining <- sum(contaminated)
  }

  if (nrow(calibrado) < 2L) stop("Phase I sample too small after cleaning.")

  list(calibrado = calibrado,
       n1_initial = cfg$n1,
       n1_boot = nrow(calibrado),
       n_out = n_out,
       n_removed = n_removed,
       n_contaminated_remaining = n_contaminated_remaining)
}

## 3. Functional statistics
## Explicit implementation supplied by the original project.
## Same statistic, numerical parameters and argument order throughout.

stat_arl <- function(x, y, statistic, h, tol, allow_nonfinite = FALSE) {
  stopifnot(statistic %in% c("Hotelling", "StdL1", "StdL2"),
            ncol(x) == ncol(y))
  z <- fda_stats_pkg(
    x = x, y = y, mu = rep(0, ncol(x)),
    step_size = h, tol = tol,
    use_correction = FALSE, paired = FALSE
  )[[statistic]]
  if (!is.numeric(z) || length(z) != 1L) stop("Invalid statistic output.")
  if (!is.finite(z) && !allow_nonfinite) stop("Non-finite monitoring statistic.")
  as.numeric(z)
}

## 4. Original smoothed bootstrap
## Both bootstrap samples are drawn from the SAME Phase I reference.
## Covariance is re-estimated from the pooled resample in each replicate.

bootstrap_arl <- function(X, n2, B, smo, h, tol, statistic) {
  n1_boot <- nrow(X)
  n2_boot <- n2
  n_boot <- n1_boot + n2_boot
  p <- ncol(X)
  boot_estadistico <- rep(NA_real_, B)

  for (b in seq_len(B)) {
    ind <- sample.int(n1_boot, size = n_boot, replace = TRUE)
    data_boot <- X[ind, , drop = FALSE]
    cov.est <- var(data_boot)
    eig <- eigen(cov.est, symmetric = TRUE)
    lambda <- eig$values
    V <- eig$vectors

    if (!all(lambda >= -tol * abs(lambda[1]))) next

    L.boot <- V %*% diag(sqrt(pmax(lambda * smo, 0)), nrow = p)
    dat <- data_boot +
      t(L.boot %*% matrix(rnorm(n_boot * p), nrow = p))

    boot_1 <- dat[seq_len(n1_boot), , drop = FALSE]
    boot_2 <- dat[n1_boot + seq_len(n2_boot), , drop = FALSE]

    boot_estadistico[b] <- stat_arl(
      boot_1, boot_2, statistic, h, tol, allow_nonfinite = TRUE
    )
  }

  # Keep at least 99% valid replicates; do not silently accept a poor UCL.
  valid <- is.finite(boot_estadistico)
  if (sum(valid) < ceiling(0.99 * B)) {
    stop("Fewer than 99% valid bootstrap statistics.")
  }
  boot_estadistico[valid]
}

arl_ucl <- function(boot, alpha) {
  stopifnot(length(alpha) > 0L,
            all(is.finite(alpha) & alpha > 0 & alpha < 1),
            length(boot) > 1L, all(is.finite(boot)))
  as.numeric(quantile(boot, probs = 1 - alpha, type = 7, names = FALSE))
}

## 5. Phase II monitoring with one FIXED Phase I sample
## Save only the successive record maxima and their time indices.
## The first crossing of every eligible UCL is exactly recoverable.
## Stop at the largest required UCL or at the censoring horizon H.

arl_monitor_records <- function(X, generator, n2, UCL_max, H,
                                statistic, h, tol) {
  record_time <- integer(H)
  record_value <- numeric(H)
  j <- 0L
  current_max <- -Inf

  for (k in seq_len(H)) {
    Y <- arl_sample(generator, n2, ncol(X))
    z <- stat_arl(X, Y, statistic, h, tol)

    if (z > current_max) {
      j <- j + 1L
      record_time[j] <- k
      record_value[j] <- z
      current_max <- z
    }
    if (z > UCL_max) break
  }

  list(time = record_time[seq_len(j)],
       value = record_value[seq_len(j)],
       observed_until = k,
       H = H)
}

arl_first_crossing <- function(records, UCL) {
  if (records$observed_until < records$H &&
      any(UCL >= tail(records$value, 1L))) {
    stop("UCL exceeds the range observed in the monitoring cache.")
  }

  RL <- rep(records$H, length(UCL))
  event <- rep(FALSE, length(UCL))
  for (i in seq_along(UCL)) {
    hit <- which(records$value > UCL[i])
    if (length(hit)) {
      RL[i] <- records$time[hit[1L]]
      event[i] <- TRUE
    }
  }
  data.frame(RL = RL, event = event)
}

## Direct run lengths for already specified limits
## Multiple UCLs share the same monitoring stream.
run_lengths <- function(X, f, n2, UCL, H, statistic, h, tol) {
  rec <- arl_monitor_records(X, f, n2, max(UCL), H, statistic, h, tol)
  arl_first_crossing(rec, UCL)
}

## 6. Optional independent Phase II diagnostics
## Fixed-length stream, not stopped at the first signal.
## For monitoring_shift = 0, it estimates the marginal FAR.
## For monitoring_shift != 0, it estimates the signal probability.

arl_diagnostic <- function(X, generator, cfg, K_diag) {
  z <- numeric(K_diag)
  for (k in seq_len(K_diag)) {
    Y <- arl_sample(generator, cfg$n2, ncol(X))
    z[k] <- stat_arl(X, Y, cfg$statistic, cfg$h, cfg$tol)
  }
  sort(z)
}

## 7. One independent control chart
## contamination_shift and monitoring_shift are separable so that
## a contaminated Phase I can also be evaluated under IC monitoring.

arl_one_chart <- function(cfg, g, alpha_min,
                          contamination_shift = 0,
                          monitoring_shift = 0,
                          K_diag = 0L) {
  phase1 <- arl_phase1(cfg, contamination_shift)
  X <- phase1$calibrado

  boot <- sort(bootstrap_arl(
    X, cfg$n2, cfg$B, cfg$smo, cfg$h, cfg$tol, cfg$statistic
  ))

  # Smallest alpha gives the largest UCL.
  UCL_max <- arl_ucl(boot, alpha_min)
  generator <- arl_generator(cfg, monitoring_shift)

  records <- arl_monitor_records(
    X, generator, cfg$n2, UCL_max, cfg$max_RL,
    cfg$statistic, cfg$h, cfg$tol
  )
  diag <- if (K_diag > 0L) arl_diagnostic(X, generator, cfg, K_diag) else numeric()

  list(g = g, boot = boot, B_valid = length(boot),
       records = records, diag = diag,
       n1_initial = phase1$n1_initial,
       n1_boot = phase1$n1_boot,
       n_out = phase1$n_out,
       n_removed = phase1$n_removed,
       n_contaminated_remaining = phase1$n_contaminated_remaining)
}

## 8. Parallel simulation cache
## Independent Phase I sample AND bootstrap UCL for each chart.
## Within each chart all candidate alphas reuse the same random data.

arl_cache_signature <- function(cfg) {
  cfg[c("scenario", "method", "statistic", "n1", "n2",
        "B", "max_RL", "smo", "tol", "h", "tt", "mu0",
        "var.teor", "corr.teor", "rho", "eps",
        "depth.mode", "depth_nb", "depth_ns")]
}

simulate_arl_cache <- function(cfg, M, seed, alpha_min,
                               contamination_shift = 0,
                               monitoring_shift = 0,
                               K_diag = 0L) {
  stopifnot(length(alpha_min) == 1L, is.finite(alpha_min),
            alpha_min > 0, alpha_min < 1,
            length(M) == 1L, M >= 2L, M == as.integer(M),
            length(K_diag) == 1L, K_diag >= 0L,
            K_diag == as.integer(K_diag),
            cfg$max_RL >= 1L, cfg$max_RL == as.integer(cfg$max_RL))

  charts <- foreach(
    g = seq_len(M),
    .packages = c("fda", "fda.usc", "fdahotelling", "qcr"),
    .options.RNG = seed,
    .errorhandling = "stop",
    .export = c(
      "func.sim.set", "fda_stats_pkg",
      "arl_mean", "arl_generator", "arl_sample", "arl_phase1",
      "stat_arl", "bootstrap_arl", "arl_ucl", "arl_monitor_records",
      "arl_diagnostic", "arl_one_chart"
    )
  ) %dorng% {
    arl_one_chart(cfg, g, alpha_min,
                  contamination_shift, monitoring_shift, K_diag)
  }

  list(signature = arl_cache_signature(cfg),
       M = M, seed = seed, alpha_min = alpha_min,
       contamination_shift = contamination_shift,
       monitoring_shift = monitoring_shift,
       K_diag = K_diag, charts = charts)
}

## 9. Evaluate any candidate alpha >= alpha_min without new simulations
## Returns one row per chart and alpha (not pooled subgroups).

evaluate_arl_cache <- function(cache, alpha, cfg = NULL) {
  if (!is.null(cfg) &&
      !identical(cache$signature, arl_cache_signature(cfg))) {
    stop("The cached simulations do not match the current configuration.")
  }
  stopifnot(length(alpha) > 0L, all(is.finite(alpha)),
            all(alpha >= cache$alpha_min & alpha < 1))

  do.call(rbind, lapply(cache$charts, function(ch) {
    UCL <- arl_ucl(ch$boot, alpha)
    d <- arl_first_crossing(ch$records, UCL)

    # Counts from independent fixed-length diagnostic monitoring.
    n_signal <- if (cache$K_diag > 0L) {
      cache$K_diag - findInterval(UCL, ch$diag)
    } else rep(NA_integer_, length(alpha))

    data.frame(
      g = ch$g, alpha = alpha, UCL = UCL,
      RL = d$RL, event = d$event, B_valid = ch$B_valid,
      n1_initial = ch$n1_initial, n1_boot = ch$n1_boot,
      n_out = ch$n_out, n_removed = ch$n_removed,
      n_contaminated_remaining = ch$n_contaminated_remaining,
      contamination_shift = cache$contamination_shift,
      monitoring_shift = cache$monitoring_shift,
      n_diag = cache$K_diag, n_signal = n_signal
    )
  }))
}

## 10. Unconditional ARL and marginal signal probability
## E[RL] is over independently calibrated charts.
## If any run is right-censored, report E[min(RL,H)] separately.
## Never replace the true ARL by 1/FAR or by the restricted estimate.

summarise_rl <- function(d) {
  stopifnot(nrow(d) > 1L, all(is.finite(d$RL)), !anyNA(d$event))
  M <- nrow(d)
  complete <- all(d$event)
  rmean <- mean(d$RL)
  rsd <- sd(d$RL)
  rse <- rsd / sqrt(M)
  q <- qt(0.975, df = M - 1L)

  # Chart-level standard error: accounts for shared Phase I and UCL.
  p <- if (all(c("n_diag", "n_signal") %in% names(d)) &&
           all(d$n_diag > 0) && !anyNA(d$n_signal)) {
    d$n_signal / d$n_diag
  } else rep(NA_real_, M)
  has_diag <- all(is.finite(p))
  FAR <- if (has_diag) mean(p) else NA_real_
  SE_FAR <- if (has_diag) sd(p) / sqrt(M) else NA_real_

  data.frame(
    M = M,
    n_charts = M,
    ARL = if (complete) rmean else NA_real_,
    SDRL = if (complete) rsd else NA_real_,
    MCSE = if (complete) rse else NA_real_,
    median_RL = if (complete) median(d$RL) else NA_real_,
    ARL_restricted = rmean,
    restricted_ARL = rmean,
    SDRL_restricted = rsd,
    SE_restricted = rse,
    restricted_MCSE = rse,
    CI_lower_restricted = max(1, rmean - q * rse),
    CI_upper_restricted = rmean + q * rse,
    n_censored = sum(!d$event),
    prop_censored = mean(!d$event),
    censoring = mean(!d$event),
    mean_UCL = if ("UCL" %in% names(d)) mean(d$UCL) else NA_real_,
    mean_B_valid = if ("B_valid" %in% names(d)) mean(d$B_valid) else NA_real_,
    FAR = FAR,
    SE_FAR = SE_FAR,
    CI_FAR_lower = if (has_diag) max(0, FAR - q * SE_FAR) else NA_real_,
    CI_FAR_upper = if (has_diag) min(1, FAR + q * SE_FAR) else NA_real_,
    inverse_FAR = if (has_diag && FAR > 0) 1 / FAR else NA_real_,
    SD_p_cond = if (has_diag) sd(p) else NA_real_,
    ARL_FAR_product = if (complete && has_diag) rmean * FAR else NA_real_
  )
}

summarise_alpha_grid <- function(raw, target_ARL) {
  ans <- do.call(rbind, lapply(split(raw, raw$alpha), function(d) {
    z <- summarise_rl(d)
    data.frame(alpha = d$alpha[1L], target_ARL = target_ARL, z,
               relative_error = if (is.finite(z$ARL)) {
                 abs(z$ARL - target_ARL) / target_ARL
               } else NA_real_)
  }))
  ans <- ans[order(ans$alpha), , drop = FALSE]
  rownames(ans) <- NULL
  ans
}

## 11. Initial alpha suggestion: interpolate between grid points.
## Restricted means may be used ONLY for pilot search; independent
## validation must check censoring and assess the unrestricted target.

suggest_alpha_star <- function(summary, target_ARL) {
  d <- summary[order(summary$alpha), , drop = FALSE]
  y <- d$ARL_restricted
  stopifnot(length(y) > 0L, all(is.finite(y)),
            all(diff(y) <= 1e-8))
  exact <- which(y == target_ARL)
  if (length(exact)) return(d$alpha[exact[1L]])
  if (target_ARL < min(y) || target_ARL > max(y)) {
    stop("Target ARL is outside the pilot grid; expand the alpha range.")
  }
  j <- which(y > target_ARL)
  j <- max(j)
  # Interpolate log(alpha) over the bracket (no extrapolation).
  w <- (target_ARL - y[j]) / (y[j + 1L] - y[j])
  exp(log(d$alpha[j]) + w * (log(d$alpha[j + 1L]) - log(d$alpha[j])))
}

## 12. Validation decision
## A censored estimate is never accepted as unrestricted ARL0.

validate_arl_summary <- function(summary, cfg) {
  summary$relative_error <- ifelse(
    is.finite(summary$ARL),
    abs(summary$ARL - cfg$target_ARL) / cfg$target_ARL,
    NA_real_
  )
  summary$accepted <- !is.na(summary$relative_error) &
    summary$n_censored == 0L &
    summary$relative_error <= cfg$validation_tolerance
  summary
}
