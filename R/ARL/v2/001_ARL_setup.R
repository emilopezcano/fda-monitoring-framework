########################################################
# ARL simulation setup (v2)
########################################################

if (!exists("arl_job", inherits = FALSE)) {
  arl_job <- list(scenario = "1A", method = "bootstrap",
                  n1 = 100L, n2 = 50L, statistic = "Hotelling")
}
if (!exists("arl_target", inherits = FALSE)) arl_target <- 200
if (!exists("arl_dir", inherits = FALSE)) arl_dir <- "R/ARL/v2"
if (!exists("arl_output_dir", inherits = FALSE)) {
  arl_output_dir <- "results/ARL/v2"
}
if (!exists("arl_reuse_results", inherits = FALSE)) arl_reuse_results <- TRUE
if (!exists("arl_run", inherits = FALSE)) {
  arl_run <- list(calibration = TRUE, ARL1 = TRUE, results = TRUE)
}

if (!exists("func.sim.set", mode = "function", inherits = TRUE) ||
    !exists("fda_stats_pkg", mode = "function", inherits = TRUE)) {
  if (!file.exists("R/000_setup.R")) stop("Missing R/000_setup.R")
  source("R/000_setup.R", local = globalenv())
}
stopifnot(exists("func.sim.set", mode = "function", inherits = TRUE),
          exists("fda_stats_pkg", mode = "function", inherits = TRUE))

library(foreach)
library(doRNG)
library(doSNOW)
library(fda)
library(fda.usc)
library(fdahotelling)
library(qcr)

## Parallel processing
## Use approximately 75% of physical cores, leaving resources free.
available <- parallel::detectCores(logical = FALSE)
if (is.na(available)) available <- parallel::detectCores()
if (is.na(available)) available <- 1L
ncores <- max(1L, as.integer(floor(0.75 * available)))

old_cl <- get0("cl", inherits = TRUE, ifnotfound = NULL)
cluster_ok <- inherits(old_cl, "cluster") &&
  length(old_cl) == ncores &&
  !inherits(try(parallel::clusterCall(old_cl, Sys.getpid), silent = TRUE),
            "try-error")

if (cluster_ok) {
  cl <- old_cl
} else {
  if (inherits(old_cl, "cluster")) {
    try(parallel::stopCluster(old_cl), silent = TRUE)
  }
  cl <- parallel::makeCluster(ncores)
}

assign("cl", cl, envir = .GlobalEnv)
doSNOW::registerDoSNOW(cl)
cat("Parallel workers:", foreach::getDoParWorkers(), "\n")


deltas <- c(0.3, 0.5, 0.7, 0.9)
etas <- c(0.02, 0.03, 0.05, 0.3, 0.5, 0.6)

smo <- 0.05
tol <- 1e-6
tt <- seq(0, 1, length.out = 25)
mu0 <- 30 * tt * (1 - tt)^(3 / 2)
var.teor <- 1

corr.teor.A <- outer(
  tt, tt, function(s, t) exp(-2 * (s - t)^2)
)
corr.teor.B <- outer(
  tt, tt, function(s, t) exp(-2 * (s - t)^2) * (s + 0.5) * (t + 0.5)
)
rho <- 0
h <- diff(tt)[1]


scenario <- arl_job$scenario
method <- arl_job$method
n1 <- arl_job$n1
n2 <- arl_job$n2
statistic <- arl_job$statistic

scenario_levels <- c("1A", "1B", "2A", "2B")
statistic_labels <- c(Hotelling = "t2", StdL1 = "l1std", StdL2 = "l2std")

stopifnot(length(scenario) == 1L, scenario %in% scenario_levels,
          identical(method, "bootstrap"),
          length(statistic) == 1L, statistic %in% names(statistic_labels),
          length(n1) == 1L, length(n2) == 1L,
          length(arl_target) == 1L, is.finite(arl_target), arl_target > 1)

scenario_type <- substr(scenario, 1, 1)
corr_type <- substr(scenario, 2, 2)
corr.teor <- if (corr_type == "A") corr.teor.A else corr.teor.B
statistic_label <- unname(statistic_labels[statistic])

valid_sizes <- if (scenario_type == "1") {
  c("100_50", "150_100", "200_100")
} else {
  c("40_20", "60_40", "80_40")
}
size_index <- match(paste(n1, n2, sep = "_"), valid_sizes)
if (is.na(size_index)) stop("Invalid sample sizes for this scenario.")

shift_name <- if (scenario_type == "1") "delta" else "eta"
shifts <- if (scenario_type == "1") deltas else etas

eps <- 0.05
depth_nb <- 2000L
depth_ns <- 0.05
depth_mode <- get0("depth.mode", inherits = TRUE, ifnotfound = NULL)
if (isTRUE(arl_run$ARL1) && any(shifts != 0) && is.null(depth_mode)) {
  stop("Define the original depth.mode before ARL simulation.")
}

## Separate reproducible seeds for calibration and final simulation
job_id <- paste(scenario, statistic_label, "boot", n1, n2, sep = "_")
job_index <- (match(scenario, scenario_levels) - 1L) * 9L +
  (size_index - 1L) * 3L + match(statistic, names(statistic_labels))

seed_calibration <- 12000L + 100L * job_index
seed_ARL1 <- 98000L + 100L * job_index
seeds <- seed_ARL1 + seq_along(shifts)


cfg <- list(
  scenario = scenario, scenario_type = scenario_type,
  corr_type = corr_type, method = method,
  statistic = statistic, statistic_label = statistic_label,
  job_id = job_id, n1 = n1, n2 = n2,

  target_ARL = arl_target,
  mc_calibration = 500L,
  mc_ARL1 = 1000L,
  B = 5000L,
  max_RL = 20000L,


  pilot_tolerance = 0.01,
  fallback_tolerance = 0.05,
  max_refinements = 12L,
  alpha_grid = c(0.002, 0.003, 0.005, 0.0075, 0.010,
                 0.0125, 0.014, 0.015, 0.020, 0.030, 0.050),

  seed_calibration = seed_calibration,
  seed_ARL1 = seed_ARL1,
  seeds = seeds,

  eps = eps, depth_nb = depth_nb, depth_ns = depth_ns,
  depth.mode = depth_mode,

  tt = tt, mu0 = mu0, var.teor = var.teor,
  corr.teor = corr.teor, h = h, rho = rho,
  smo = smo, tol = tol,
  shifts = shifts, shift_name = shift_name,
  reuse_results = arl_reuse_results
)

stopifnot(cfg$max_RL > cfg$target_ARL, cfg$B > 1L,
          cfg$mc_calibration > 1L, cfg$mc_ARL1 > 1L,
          all(cfg$alpha_grid > 0 & cfg$alpha_grid < 1),
          is.finite(cfg$pilot_tolerance), cfg$pilot_tolerance > 0,
          is.finite(cfg$fallback_tolerance),
          cfg$fallback_tolerance >= cfg$pilot_tolerance,
          cfg$fallback_tolerance < 1,
          cfg$max_refinements >= 0L,
          cfg$max_refinements == as.integer(cfg$max_refinements))


paths <- list(
  calibration = file.path(arl_output_dir, "calibration"),
  simulation = file.path(arl_output_dir, "simulation")
)
invisible(lapply(paths, dir.create, recursive = TRUE, showWarnings = FALSE))


result_id <- if (cfg$target_ARL == 200) {
  cfg$job_id
} else {
  paste0(cfg$job_id, "_ARL0_", cfg$target_ARL)
}
files <- list(
  calibration = file.path(paths$calibration, paste0(result_id, ".rds")),
  simulation = file.path(paths$simulation, paste0(result_id, ".csv"))
)

cat("Experiment:", cfg$job_id, "| Target ARL0:", cfg$target_ARL, "\n")
