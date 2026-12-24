########################################################
# Common functions for ARL experiments (v2)
# Source after 001_ARL_setup.R.
########################################################


arl_generator <- function(cfg, shift = 0) {
  
  stopifnot(length(shift) == 1L, is.finite(shift))
  

  if (cfg$scenario_type == "1") {
    
    trend <- cfg$mu0 + shift
    
  } else if (cfg$scenario_type == "2") {
    
    trend <- (1 - shift) * cfg$mu0 +
      shift * 30 * cfg$tt^(3 / 2) * (1 - cfg$tt)
    
  } else {
    
    stop("Unknown scenario type.")
    
  }
  
  func.sim.set(
    t = cfg$tt,
    var.teor = cfg$var.teor,
    trend.teor = trend,
    corr.teor = cfg$corr.teor,
    rho = cfg$rho
  )
  
}

arl_sample <- function(generator, n, p) {
  
  X <- t(generator(n))
  
  stopifnot(
    is.matrix(X),
    nrow(X) == n,
    ncol(X) == p,
    all(is.finite(X))
  )
  
  X
}



arl_phase1 <- function(cfg, shift = 0) {
  
  stopifnot(length(shift) == 1L, is.finite(shift))
  
  f0 <- arl_generator(cfg, 0)
  p <- length(cfg$tt)
  
  if (shift == 0) {
    
    ## In control: no contamination and no outlier removal
    calibrado <- arl_sample(f0, cfg$n1, p)
    
  } else {
    
    ## Original contamination design
    stopifnot(cfg$eps > 0, cfg$eps < 1)
    
    f1 <- arl_generator(cfg, shift)
    n_out <- max(1L, ceiling(cfg$eps * cfg$n1))
    
    if (n_out >= cfg$n1) {
      stop("Too many contaminated curves.")
    }
    
    calibrado <- rbind(
      arl_sample(f0, cfg$n1 - n_out, p),
      arl_sample(f1, n_out, p)
    )
    
    
    calibrado <- calibrado[
      sample.int(nrow(calibrado)), , drop = FALSE
    ]
    
   
    if (is.null(cfg$depth.mode)) {
      stop("Define the original depth.mode.")
    }
    
    fdchart <- fdqcd(as.data.frame(calibrado))
    
    fddep <- fdqcs.depth(
      fdchart,
      depth = cfg$depth.mode,
      nb = cfg$depth_nb,
      plot = FALSE,
      ns = cfg$depth_ns
    )
    
    out <- fddep$out
    
    if (length(out) > 0L) {
      
      stopifnot(
        is.numeric(out),
        all(is.finite(out)),
        all(out == as.integer(out)),
        all(out >= 1L & out <= nrow(calibrado))
      )
      
      calibrado <- calibrado[
        -unique(as.integer(out)), , drop = FALSE
      ]
      
    }
    
  }
  
  if (nrow(calibrado) < 2L) {
    stop("Phase I sample too small after cleaning.")
  }
  
  calibrado
}


########################################################
# 3. Functional statistics
########################################################

stat_arl <- function(x, y, statistic, h, tol,
                     allow_nonfinite = FALSE) {
  
  stopifnot(
    statistic %in% c("Hotelling", "StdL1", "StdL2"),
    ncol(x) == ncol(y)
  )
  
  z <- fda_stats_pkg(
    x = x,
    y = y,
    mu = rep(0, ncol(x)),
    step_size = h,
    tol = tol,
    use_correction = FALSE,
    paired = FALSE
  )[[statistic]]
  
  if (!is.numeric(z) || length(z) != 1L) {
    stop("Invalid statistic output.")
  }
  
  if (!is.finite(z) && !allow_nonfinite) {
    stop("Non-finite monitoring statistic.")
  }
  
  as.numeric(z)
}


########################################################
# 4. Original smoothed two-sample bootstrap
########################################################

bootstrap_arl <- function(X, n2, B, smo, h, tol, statistic) {
  
  n1_boot <- nrow(X)
  n2_boot <- n2
  n_boot <- n1_boot + n2_boot
  p <- ncol(X)
  
  boot_estadistico <- rep(NA_real_, B)
  
  for (b in seq_len(B)) {
    
    ind <- sample.int(
      n1_boot,
      size = n_boot,
      replace = TRUE
    )
    
    data_boot <- X[ind, , drop = FALSE]
    
    cov.est <- var(data_boot)
    
    eig <- eigen(cov.est, symmetric = TRUE)
    
    lambda <- eig$values
    V <- eig$vectors
    
    if (!all(lambda >= -tol * abs(lambda[1]))) {
      next
    }
    
    L.boot <- V %*%
      diag(sqrt(pmax(lambda * smo, 0)), nrow = p)
    
    dat <- data_boot +
      t(L.boot %*% matrix(
        rnorm(n_boot * p),
        nrow = p
      ))
    
    boot_1 <- dat[seq_len(n1_boot), , drop = FALSE]
    
    boot_2 <- dat[
      n1_boot + seq_len(n2_boot), , drop = FALSE
    ]
    
    boot_estadistico[b] <- stat_arl(
      boot_1, boot_2, statistic, h, tol,
      allow_nonfinite = TRUE
    )
    
  }
  
  ## Require at least 99% valid bootstrap statistics
  valid <- is.finite(boot_estadistico)
  
  if (sum(valid) < ceiling(0.99 * B)) {
    stop("Fewer than 99% valid bootstrap statistics.")
  }
  
  sort(boot_estadistico[valid])
}

## Upper control limit
arl_ucl <- function(boot, alpha) {
  
  stopifnot(
    length(boot) > 1L,
    all(is.finite(boot)),
    length(alpha) > 0L,
    all(is.finite(alpha) & alpha > 0 & alpha < 1)
  )
  
  as.numeric(quantile(
    boot,
    probs = 1 - alpha,
    type = 7,
    names = FALSE
  ))
}


########################################################
# 5. Phase II monitoring and first signal
########################################################

## Save record maxima only; stop at the largest UCL or H
arl_monitor_records <- function(X, generator, n2, UCL_max,
                                H, statistic, h, tol) {
  
  stopifnot(length(UCL_max) == 1L, is.finite(UCL_max),
            length(H) == 1L, H >= 1L, H == as.integer(H))
  
  record_time <- integer(H)
  record_value <- numeric(H)
  
  current_max <- -Inf
  j <- 0L
  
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
  
  list(
    time = record_time[seq_len(j)],
    value = record_value[seq_len(j)],
    observed_until = k,
    H = H
  )
}

## Recover the first crossing of each candidate UCL
arl_first_crossing <- function(records, UCL) {
  
  stopifnot(length(UCL) > 0L, all(is.finite(UCL)))
  
  if (records$observed_until < records$H &&
      any(UCL >= tail(records$value, 1L))) {
    stop("UCL exceeds the range of the monitoring cache.")
  }
  
  RL <- rep(records$H, length(UCL))
  event <- rep(FALSE, length(UCL))
  
  ## Record maxima are strictly increasing; use strict crossing
  for (i in seq_along(UCL)) {
    
    hit <- which(records$value > UCL[i])
    
    if (length(hit) > 0L) {
      
      RL[i] <- records$time[hit[1L]]
      event[i] <- TRUE
      
    }
    
  }
  
  data.frame(RL = RL, event = event)
}



arl_one_chart <- function(cfg, alpha_min, shift = 0) {
  
  ## Phase I
  X <- arl_phase1(cfg, shift)
  
  ## Bootstrap from the fixed Phase I sample
  boot <- bootstrap_arl(
    X, cfg$n2, cfg$B, cfg$smo,
    cfg$h, cfg$tol, cfg$statistic
  )
  
  ## Smallest alpha gives the largest control limit
  UCL_max <- arl_ucl(boot, alpha_min)
  
  ## Phase II
  generator <- arl_generator(cfg, shift)
  
  records <- arl_monitor_records(
    X, generator, cfg$n2, UCL_max,
    cfg$max_RL, cfg$statistic, cfg$h, cfg$tol
  )
  
  list(boot = boot, records = records)
}



arl_cache_signature <- function(cfg) {
  
  list(
    version = 2L,
    settings = cfg[c(
      "scenario", "scenario_type", "method", "statistic",
      "n1", "n2", "B", "max_RL", "smo", "tol", "h",
      "tt", "mu0", "var.teor", "corr.teor", "rho",
      "eps", "depth.mode", "depth_nb", "depth_ns"
    )]
  )
}



simulate_arl_cache <- function(cfg, M, seed, alpha_min, shift = 0) {
  
  stopifnot(
    length(M) == 1L,
    is.finite(M),
    M >= 2L,
    M == as.integer(M),
    length(alpha_min) == 1L,
    is.finite(alpha_min),
    alpha_min > 0,
    alpha_min < 1,
    length(shift) == 1L,
    is.finite(shift)
  )
  
  charts <- foreach(
    g = seq_len(M),
    .packages = c("fda", "fda.usc", "fdahotelling", "qcr"),
    .options.RNG = seed,
    .errorhandling = "stop",
    .export = c(
      "func.sim.set",
      "fda_stats_pkg",
      "arl_generator",
      "arl_sample",
      "arl_phase1",
      "stat_arl",
      "bootstrap_arl",
      "arl_ucl",
      "arl_monitor_records",
      "arl_one_chart"
    )
  ) %dorng% {
    
    arl_one_chart(cfg, alpha_min, shift)
    
  }
  
  list(
    signature = arl_cache_signature(cfg),
    M = M,
    seed = seed,
    alpha_min = alpha_min,
    shift = shift,
    charts = charts
  )
}



evaluate_arl_cache <- function(cache, alpha, cfg) {
  
  if (!identical(cache$signature, arl_cache_signature(cfg))) {
    stop("The cache does not match the current configuration.")
  }
  
  stopifnot(
    length(alpha) > 0L,
    all(is.finite(alpha)),
    all(alpha >= cache$alpha_min & alpha < 1)
  )
  
  do.call(rbind, lapply(seq_along(cache$charts), function(g) {
    
    ch <- cache$charts[[g]]
    
    UCL <- arl_ucl(ch$boot, alpha)
    
    d <- arl_first_crossing(ch$records, UCL)
    
    data.frame(
      g = g,
      alpha = alpha,
      RL = d$RL,
      event = d$event
    )
    
  }))
}



summarise_rl <- function(d) {
  
  stopifnot(
    nrow(d) >= 2L,
    all(is.finite(d$RL)),
    all(d$RL >= 1),
    is.logical(d$event),
    !anyNA(d$event)
  )
  
  M <- nrow(d)
  n_censored <- sum(!d$event)
  
  data.frame(
    M = M,
    ARL = if (n_censored == 0L) mean(d$RL) else NA_real_,
    ARL_restricted = mean(d$RL),
    n_censored = n_censored,
    SDRL = if (n_censored == 0L) sd(d$RL) else NA_real_,
    MCSE = if (n_censored == 0L) sd(d$RL) / sqrt(M) else NA_real_
  )
}



