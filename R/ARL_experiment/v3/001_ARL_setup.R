########################################################
# ARL simulation setup (v3)
# One scenario, statistic, method and size pair per job.
# Run from the root of the paper repository.
########################################################

## Parallel processing setup
ncores <- 16

if (exists("cl") && inherits(cl, "cluster")) {
  try(parallel::stopCluster(cl), silent = TRUE)
}

cl <- parallel::makeCluster(ncores)
registerDoSNOW(cl)

cat("Parallel workers:", foreach::getDoParWorkers(), "\n")


## 1. Experiment selection
## Defaults are used only if no individual job is supplied.
if (!exists("arl_job", inherits = FALSE)) {
  arl_job <- list(scenario = "1A", method = "bootstrap",
                  n1 = 100L, n2 = 50L, statistic = "Hotelling")
}
if (!exists("arl_statistics", inherits = FALSE)) {
  arl_statistics <- arl_job$statistic
  if (is.null(arl_statistics)) arl_statistics <- "Hotelling"
}
if (!exists("arl_target", inherits = FALSE)) arl_target <- 200
if (!exists("arl_dir", inherits = FALSE)) {
  arl_dir <- "R/ARL_experiment/v3"
}
if (!exists("arl_output_dir", inherits = FALSE)) {
  arl_output_dir <- "results/ARL_experiment/v3"
}
if (!exists("arl_reuse_results", inherits = FALSE)) {
  arl_reuse_results <- TRUE
}
if (!exists("arl_run", inherits = FALSE)) {
  arl_run <- list(calibration = TRUE, validation = TRUE,
                  ARL1 = TRUE, results = TRUE)
}

## 2. Original project dependencies
if (!exists("func.sim.set", mode = "function", inherits = TRUE) ||
    !exists("fda_stats_pkg", mode = "function", inherits = TRUE)) {
  if (!file.exists("R/000_setup.R")) stop("Missing R/000_setup.R")
  source("R/000_setup.R", local = TRUE)
}

if (!exists("func.sim.set", mode = "function", inherits = TRUE) ||
    !exists("fda_stats_pkg", mode = "function", inherits = TRUE)) {
  stop("Load func.sim.set() and fda_stats_pkg() from the original project.")
}

library(foreach)
library(doRNG)
library(doSNOW)
library(fda)
library(fda.usc)
library(fdahotelling)
library(qcr)

## 3. Parallel processing setup
## Reuse the registered backend across individual experiments.
if (!foreach::getDoParRegistered()) {
  if (exists("cl", inherits = TRUE) && inherits(get("cl"), "cluster")) {
    doSNOW::registerDoSNOW(get("cl"))
  } else {
    available <- parallel::detectCores()
    ncores <- if (is.na(available)) 1L else max(1L, available - 1L)
    if (ncores > 1L) {
      cl <- parallel::makeCluster(ncores)
      assign("cl", cl, envir = .GlobalEnv)
      doSNOW::registerDoSNOW(cl)
    } else {
      foreach::registerDoSEQ()
    }
  }
}

## 4. Original simulation settings

## Functional mean constant shift (scenarios 1A and 1B)
deltas <- c(0, 0.3, 0.5, 0.7, 0.9)

## Shape change (scenarios 2A and 2B; all statistics)
etas <- c(0, 0.3, 0.5, 0.6)

## Smoothing parameter
smo <- 0.05

## Nominal false alarm level in the original power study
alpha <- 0.05

## Number of Monte Carlo simulations in the original study
mc <- mc_reps <- 1000L
mc_chart <- 500L

## Original resampling and monitoring sizes (power study only)
B_sim <- 500L
P_sim <- 500L
K <- 20L

## Tolerance for eigenvalues
tol <- 1e-6

## Grid and in-control functional mean
tt <- seq(0, 1, length.out = 25)
mu0 <- 30 * tt * (1 - tt)^(3 / 2)

## Theoretical variance
var.teor <- 1

## Theoretical correlation structure (Scenarios A)
corr.teor.A <- outer(
  tt, tt,
  function(s, t) exp(-2 * (s - t)^2)
)

## Theoretical correlation structure (Scenarios B)
corr.teor.B <- outer(
  tt, tt,
  function(s, t) exp(-2 * (s - t)^2) * (s + 0.5) * (t + 0.5)
)

## Trimming parameter and grid step
rho <- 0
h <- diff(tt)[1]

## 5. Identify the individual experiment
scenario <- arl_job$scenario
method <- arl_job$method
n1 <- arl_job$n1
n2 <- arl_job$n2
statistic <- arl_statistics

statistic_labels <- c(Hotelling = "t2", StdL1 = "l1std", StdL2 = "l2std")
scenario_levels <- c("1A", "1B", "2A", "2B")

stopifnot(length(scenario) == 1L, scenario %in% scenario_levels,
          length(method) == 1L, method == "bootstrap",
          length(statistic) == 1L, statistic %in% names(statistic_labels),
          length(n1) == 1L, length(n2) == 1L,
          is.finite(n1), is.finite(n2), n1 == as.integer(n1),
          n2 == as.integer(n2),
          length(arl_target) == 1L, is.finite(arl_target),
          arl_target > 1)

if (!is.null(arl_job$statistic) &&
    !identical(as.character(arl_job$statistic), as.character(statistic))) {
  stop("arl_job$statistic and arl_statistics must agree.")
}

statistic_label <- unname(statistic_labels[statistic])
scenario_type <- substr(scenario, 1, 1)
corr_type <- substr(scenario, 2, 2)
corr.teor <- if (corr_type == "A") corr.teor.A else corr.teor.B

## Original sample sizes
valid_sizes <- if (scenario_type == "1") {
  c("100_50", "150_100", "200_100")
} else {
  c("40_20", "60_40", "80_40")
}
size_index <- match(paste(n1, n2, sep = "_"), valid_sizes)
if (is.na(size_index)) stop("Invalid n1/n2 for the selected scenario.")

## Change parameter for the selected experiment
shift_name <- if (scenario_type == "1") "delta" else "eta"
shifts <- if (scenario_type == "1") deltas else etas
shift_values <- setNames(list(shifts), statistic)

## 6. Original Phase I contamination and cleaning settings
eps <- 0.05
n_out <- max(1L, ceiling(eps * n1))
depth_nb <- 2000L
depth_ns <- 0.05

## Use the actual depth method defined in the original project.
## Do not assume an alternative depth method.
depth_mode <- if (exists("depth.mode", inherits = TRUE)) {
  get("depth.mode", inherits = TRUE)
} else {
  NULL
}
if (is.null(depth_mode) && isTRUE(arl_run$ARL1)) {
  message("depth.mode not found; define the original value before ARL1 cleaning.")
}

## 7. Reproducible seeds for this individual experiment
job_id <- paste(scenario, statistic_label, "boot", n1, n2, sep = "_")
job_index <- (match(scenario, scenario_levels) - 1L) * 9L +
  (size_index - 1L) * 3L + match(statistic, names(statistic_labels))

## Separate streams for calibration, validation and ARL1.
## Keep the calibration seed fixed when comparing candidate alpha values.
seed_calibration <- 12000L + 100L * job_index
seed_validation <- 67000L + 100L * job_index
seed_ARL1 <- 98000L + 100L * job_index
seeds <- seed_ARL1 + seq_along(shifts)

## 8. ARL-specific settings
## These do not change the original power-study parameters.
## Same B in calibration, validation and ARL1, since B affects UCL.
cfg <- list(
  scenario = scenario,
  scenario_type = scenario_type,
  corr_type = corr_type,
  method = method,
  statistic = statistic,
  statistics = statistic,
  statistic_label = statistic_label,
  job_id = job_id,
  n1 = n1,
  n2 = n2,

  ## Nominal level and target unconditional in-control ARL
  alpha_nominal = alpha,
  target_ARL = arl_target,

  ## Number of independently generated control charts
  mc_calibration = 500L,
  mc_validation = 2000L,
  mc_ARL1 = 1000L,

  ## Bootstrap and run-length settings
  B = 5000L,
  B_sim = B_sim,
  P_sim = P_sim,
  mc_reps_sim = mc_reps,
  K_diag = 1000L,
  max_RL = 10000L,

  ## Candidate levels; alpha_star will be estimated for this job.
  alpha_grid = c(0.002, 0.003, 0.005, 0.0075, 0.010,
                 0.0125, 0.014, 0.015, 0.020, 0.030, 0.050),
  validation_tolerance = 0.05,
  max_refinement_attempts = 3L,
  refinement_relative_step = 0.10,

  ## Reproducibility
  seed_calibration = seed_calibration,
  seed_validation = seed_validation,
  seed_ARL1 = seed_ARL1,
  seeds = seeds,

  ## Contamination and Phase I cleaning
  eps = eps,
  depth_nb = depth_nb,
  depth_ns = depth_ns,
  depth.mode = depth_mode,
  diagnose_contaminated_ARL0 = TRUE,

  ## Functional model
  tt = tt,
  mu0 = mu0,
  var.teor = var.teor,
  corr.teor = corr.teor,
  h = h,
  rho = rho,
  smo = smo,
  tol = tol,
  deltas = deltas,
  etas = etas,
  shifts = shifts,
  shift_name = shift_name,
  shift_values = shift_values,

  ## Execution controls
  reuse_results = arl_reuse_results
)

stopifnot(cfg$max_RL > cfg$target_ARL,
          all(cfg$alpha_grid > 0 & cfg$alpha_grid < 1),
          cfg$B > 1L, cfg$mc_calibration > 1L, cfg$mc_validation > 1L)

## 9. Results paths, isolated by experiment and target ARL
job_dir <- file.path(arl_output_dir, cfg$job_id,
                     paste0("ARL0_", cfg$target_ARL))
paths <- setNames(
  file.path(job_dir, c("calibration", "validation", "simulation",
                       "tables", "figures")),
  c("calibration", "validation", "simulation", "tables", "figures")
)
invisible(lapply(paths, dir.create, recursive = TRUE, showWarnings = FALSE))

files <- list(
  calibration = file.path(paths[["calibration"]], "calibration.rds"),
  validation = file.path(paths[["validation"]], "validation.rds"),
  simulation = file.path(paths[["simulation"]], "simulation.rds"),
  progress = file.path(paths[["simulation"]], "simulation_partial.rds")
)

message("Experiment: ", cfg$job_id,
        " | Target ARL0: ", cfg$target_ARL,
        " | Workers: ", foreach::getDoParWorkers())
