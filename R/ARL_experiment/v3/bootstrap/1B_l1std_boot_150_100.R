########################################################
# ARL simulation for Scenario 1B:
#   * Standardized L^1 statistic
#   * Bootstrap method
#   * n_1 = 150 (calibration sample size)
#   * n_2 = 100 (monitoring sample size)
#
# Run from the root of the paper repository, either
# individually or via 000_run_ARL.R.
########################################################

## Specific experiment
expected_job <- list(
  scenario = "1B",
  method = "bootstrap",
  n1 = 150L,
  n2 = 100L,
  statistic = "StdL1"
)

## When called by the master script, verify the selected job.
## When sourced directly, replace any previous experiment selection.
if (!identical(environment(), globalenv()) &&
    exists("arl_job", inherits = FALSE)) {
  if (!isTRUE(all.equal(arl_job, expected_job))) {
    stop("The master job does not match this individual script.")
  }
}
arl_job <- expected_job
arl_statistics <- "StdL1"

## The master script may supply these controls.
## Default for an independent run: target ARL0 = 200.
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
  arl_run <- list(
    calibration = TRUE,
    validation = TRUE,
    ARL1 = TRUE,
    results = TRUE
  )
}

## Verify the common scripts required by this run.
stage_scripts <- c(
  calibration = "003_ARL0_calibration.R",
  validation = "004_ARL0_validation.R",
  ARL1 = "005_ARL1_simulation.R",
  results = "006_ARL_results.R"
)
stopifnot(is.list(arl_run), all(names(stage_scripts) %in% names(arl_run)),
          all(vapply(arl_run[names(stage_scripts)], function(x) {
            is.logical(x) && length(x) == 1L && !is.na(x)
          }, logical(1))))
required <- c("001_ARL_setup.R", "002_ARL_functions.R",
              unname(stage_scripts[unlist(arl_run[names(stage_scripts)])]))
missing <- required[!file.exists(file.path(arl_dir, required))]
if (length(missing)) {
  stop("Missing ARL scripts:\n", paste(missing, collapse = "\n"), call. = FALSE)
}

cat("--- Scenario 1B, L1std, Bootstrap, 150/100 ---\n")
job_start <- Sys.time()

## 1. Common setup and functions
source(file.path(arl_dir, "001_ARL_setup.R"), local = TRUE)
source(file.path(arl_dir, "002_ARL_functions.R"), local = TRUE)

stopifnot(identical(cfg$job_id, "1B_l1std_boot_150_100"),
          cfg$statistic == "StdL1",
          cfg$n1 == 150L, cfg$n2 == 100L)

## 2. Initial calibration, under control
if (isTRUE(arl_run$calibration)) {
  source(file.path(arl_dir, "003_ARL0_calibration.R"), local = TRUE)
}

## 3. Independent validation and refinement of alpha_star
if (isTRUE(arl_run$validation)) {
  source(file.path(arl_dir, "004_ARL0_validation.R"), local = TRUE)
}

## 4. ARL1 simulation, at the accepted alpha_star
## delta = 0: no contamination or cleaning
## delta != 0: original 5% contamination and depth-based cleaning
if (isTRUE(arl_run$ARL1)) {
  source(file.path(arl_dir, "005_ARL1_simulation.R"), local = TRUE)
}

## 5. Consolidate individual and available cross-experiment results
if (isTRUE(arl_run$results)) {
  source(file.path(arl_dir, "006_ARL_results.R"), local = TRUE)
}

cat("END Scenario 1B, L1std, Bootstrap, 150/100 | ",
    format(Sys.time() - job_start, digits = 3), "\n", sep = "")
