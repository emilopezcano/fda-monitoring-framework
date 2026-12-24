########################################################
# Master script: ARL simulation study
########################################################

## Simulation scenarios
scenarios <- c("1A", "1B", "2A", "2B")

## Statistics
statistics <- c("t2", "l1std", "l2std")

## Method
methods <- "bootstrap"

## Sample sizes by scenario
sample_sizes <- data.frame(
  scenario = rep(c("1A", "1B", "2A", "2B"), each = 3),
  n1 = c(100, 150, 200,
         100, 150, 200,
         40,  60,  80,
         40,  60,  80),
  n2 = c(50, 100, 100,
         50, 100, 100,
         20,  40,  40,
         20,  40,  40),
  stringsAsFactors = FALSE
)

## Select experiments (NULL = all)
selected_jobs <- NULL

## Target in-control ARL
target_ARL <- 200

## Execution controls
arl_run <- list(
  calibration = TRUE,
  ARL1 = TRUE,
  results = TRUE
)

reuse_results <- TRUE

## Paths
arl_dir <- "R/ARL/v2"
output_dir <- "results/ARL/v2"


########################################################
# 1. Simulation design
########################################################

## Select sample sizes
sizes <- subset(
  sample_sizes,
  scenario %in% scenarios
)

## Combine scenarios, statistics and sample sizes
jobs <- merge(
  sizes,
  expand.grid(
    statistic = statistics,
    method = methods,
    stringsAsFactors = FALSE
  ),
  by = NULL
)

## Names of the statistics
statistic_names <- c(
  t2 = "Hotelling",
  l1std = "StdL1",
  l2std = "StdL2"
)

## Method name
method_labels <- c(
  bootstrap = "boot"
)

jobs$statistic_name <- unname(
  statistic_names[jobs$statistic]
)

jobs$method_label <- unname(
  method_labels[jobs$method]
)

## Experiment identifiers
jobs$job_id <- with(
  jobs,
  paste(
    scenario,
    statistic,
    method_label,
    n1,
    n2,
    sep = "_"
  )
)

## Individual simulation scripts
jobs$script <- file.path(
  arl_dir,
  "scenarios",
  paste0(jobs$job_id, ".R")
)

## Order experiments
jobs <- jobs[
  order(
    match(jobs$scenario, scenarios),
    match(jobs$statistic, statistics),
    jobs$n1,
    jobs$n2
  ),
]

## Select particular experiments
if (!is.null(selected_jobs)) {
  
  unknown <- setdiff(
    selected_jobs,
    jobs$job_id
  )
  
  if (length(unknown) > 0L) {
    stop(
      "Unknown experiments: ",
      paste(unknown, collapse = ", ")
    )
  }
  
  jobs <- jobs[
    jobs$job_id %in% selected_jobs,
    ,
    drop = FALSE
  ]
  
}

## Check experiments
stopifnot(
  nrow(jobs) > 0L,
  !anyDuplicated(jobs$job_id),
  !anyNA(jobs$statistic_name),
  !anyNA(jobs$method_label)
)

## Print experiments
print(
  jobs[, c(
    "scenario",
    "statistic",
    "n1",
    "n2",
    "job_id"
  )],
  row.names = FALSE
)

cat("Number of experiments:", nrow(jobs), "\n")


########################################################
# 2. Output directories
########################################################

## Calibration results
dir.create(
  file.path(output_dir, "calibration"),
  recursive = TRUE,
  showWarnings = FALSE
)

## Simulation results
dir.create(
  file.path(output_dir, "simulation"),
  recursive = TRUE,
  showWarnings = FALSE
)


########################################################
# 3. Check simulation scripts
########################################################

shared_scripts <- c(
  "001_ARL_setup.R",
  "002_ARL_functions.R",
  if (arl_run$calibration) "003_ARL0_calibration.R",
  if (arl_run$ARL1) "004_ARL1_simulation.R",
  if (arl_run$results) "005_ARL_results.R"
)

needed <- c(
  file.path(arl_dir, shared_scripts),
  jobs$script
)

missing <- needed[!file.exists(needed)]

if (length(missing) > 0L) {
  
  stop(
    "Missing scripts:\n",
    paste(missing, collapse = "\n"),
    call. = FALSE
  )
  
}


########################################################
# 4. Execute simulation experiments
########################################################

cat("--- ARL simulation study ---\n")

start0 <- Sys.time()

for (j in seq_len(nrow(jobs))) {
  
  job <- jobs[j, , drop = FALSE]
  
  start <- Sys.time()
  
  cat(
    "\n[",
    format(start, "%H:%M"),
    "] Running ARL experiment: ",
    job$job_id,
    "\n",
    sep = ""
  )
  
  ## Independent environment for each experiment
  job_env <- new.env(parent = globalenv())
  
  ## Experiment configuration
  job_env$arl_job <- list(
    scenario = job$scenario,
    method = job$method,
    statistic = job$statistic_name,
    n1 = job$n1,
    n2 = job$n2
  )
  
  ## General settings
  job_env$arl_statistics <- job$statistic_name
  job_env$arl_target <- target_ARL
  job_env$arl_dir <- arl_dir
  job_env$arl_output_dir <- output_dir
  job_env$arl_reuse_results <- reuse_results
  job_env$arl_run <- arl_run
  
  ## Execute individual simulation script
  source(
    job$script,
    local = job_env
  )
  
  cat(
    "\t",
    format(Sys.time() - start, digits = 3),
    "\n"
  )
  
}


########################################################
# 5. End simulation study
########################################################

end <- Sys.time()

cat(
  "\nTotal execution time: ",
  format(end - start0, digits = 3),
  "\n",
  sep = ""
)