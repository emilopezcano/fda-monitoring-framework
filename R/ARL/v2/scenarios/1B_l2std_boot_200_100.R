########################################################
# ARL simulation for Scenario 1B:
#   * Standardized L2 statistic
#   * Bootstrap method
#   * n_1 = 200 (calibration sample size)
#   * n_2 = 100 (monitoring sample size)
# Run from the root of the paper repository.
########################################################

## 1. Individual experiment
expected_job <- list(
  scenario = "1B",
  method = "bootstrap",
  n1 = 200L,
  n2 = 100L,
  statistic = "StdL2"
)

## Check the job supplied by the master, if applicable.
if (!identical(environment(), globalenv()) &&
    exists("arl_job", inherits = FALSE)) {
  stopifnot(isTRUE(all.equal(arl_job[names(expected_job)], expected_job)))
}
arl_job <- expected_job

## Execution controls (defaults for an individual run)
if (!exists("arl_target", inherits = FALSE)) arl_target <- 200
if (!exists("arl_dir", inherits = FALSE)) arl_dir <- "R/ARL/v2"
if (!exists("arl_output_dir", inherits = FALSE)) {
  arl_output_dir <- "results/ARL/v2"
}
if (!exists("arl_reuse_results", inherits = FALSE)) arl_reuse_results <- TRUE
if (!exists("arl_run", inherits = FALSE)) {
  arl_run <- list(calibration = TRUE, ARL1 = TRUE, results = TRUE)
}

stage_scripts <- c(
  calibration = "003_ARL0_calibration.R",
  ARL1 = "004_ARL1_simulation.R",
  results = "005_ARL_results.R"
)
stopifnot(all(names(stage_scripts) %in% names(arl_run)),
          all(vapply(arl_run[names(stage_scripts)], function(x) {
            is.logical(x) && length(x) == 1L && !is.na(x)
          }, logical(1))))
required <- c(
  "001_ARL_setup.R",
  "002_ARL_functions.R",
  unname(stage_scripts[unlist(arl_run[names(stage_scripts)])])
)
missing <- required[!file.exists(file.path(arl_dir, required))]
if (length(missing)) stop("Missing ARL scripts: ", paste(missing, collapse = ", "))

cat("--- Scenario 1B, Standardized L2, Bootstrap, 200/100 ---\n")
job_start <- Sys.time()

## 2. Common settings and functions
source(file.path(arl_dir, "001_ARL_setup.R"), local = TRUE)
source(file.path(arl_dir, "002_ARL_functions.R"), local = TRUE)

stopifnot(identical(cfg$job_id, "1B_l2std_boot_200_100"))

## 3. Calibrate alpha_star under control
if (isTRUE(arl_run$calibration)) {
  source(file.path(arl_dir, "003_ARL0_calibration.R"), local = TRUE)
}

## 4. Independent ARL0 and ARL1 simulation
## Zero shift: clean Phase I; nonzero shift: original contamination and cleaning.
if (isTRUE(arl_run$ARL1)) {
  source(file.path(arl_dir, "004_ARL1_simulation.R"), local = TRUE)
}

## 5. Save the final table (delta or eta, alpha_star, ARL)
if (isTRUE(arl_run$results)) {
  source(file.path(arl_dir, "005_ARL_results.R"), local = TRUE)
}

cat("END 1B_l2std_boot_200_100 | ", format(Sys.time() - job_start, digits = 3), "\n", sep = "")
