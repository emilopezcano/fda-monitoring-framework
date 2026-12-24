########################################################
# Master script: ARL simulation study (v2)
# Run from the root of the paper repository.
########################################################

## 1. Select experiments
scenarios <- c("1A", "1B", "2A", "2B")
statistics <- c("t2", "l1std", "l2std")
sample_sizes <- data.frame(
  scenario = rep(c("1A", "1B", "2A", "2B"), each = 3),
  n1 = c(100, 150, 200, 100, 150, 200, 40, 60, 80, 40, 60, 80),
  n2 = c(50, 100, 100, 50, 100, 100, 20, 40, 40, 20, 40, 40)
)

## NULL runs all selected experiments.
## Example: selected_jobs <- "1A_t2_boot_100_50"
selected_jobs <- NULL

target_ARL <- 200
reuse_results <- TRUE
arl_run <- list(calibration = TRUE, ARL1 = TRUE, results = TRUE)

arl_dir <- "R/ARL/v2"
output_dir <- "results/ARL/v2"

statistic_names <- c(t2 = "Hotelling", l1std = "StdL1", l2std = "StdL2")
stopifnot(all(scenarios %in% sample_sizes$scenario),
          all(statistics %in% names(statistic_names)))

jobs <- merge(
  subset(sample_sizes, scenario %in% scenarios),
  data.frame(statistic = statistics),
  by = NULL
)
jobs$job_id <- with(jobs, paste(scenario, statistic, "boot", n1, n2, sep = "_"))
jobs <- jobs[order(match(jobs$scenario, scenarios), jobs$n1,
                   match(jobs$statistic, statistics)), , drop = FALSE]

if (!is.null(selected_jobs)) {
  stopifnot(all(selected_jobs %in% jobs$job_id))
  jobs <- jobs[jobs$job_id %in% selected_jobs, , drop = FALSE]
}
stopifnot(nrow(jobs) > 0L, !anyDuplicated(jobs$job_id))

jobs$script <- file.path(arl_dir, "scenarios", paste0(jobs$job_id, ".R"))
missing <- jobs$script[!file.exists(jobs$script)]
if (length(missing)) stop("Missing scripts: ", paste(missing, collapse = ", "))

print(jobs[, c("scenario", "statistic", "n1", "n2", "job_id")],
      row.names = FALSE)
cat("Number of experiments:", nrow(jobs), "\n")


start0 <- Sys.time()

for (j in seq_len(nrow(jobs))) {

  job <- jobs[j, , drop = FALSE]
  job_env <- new.env(parent = globalenv())

  job_env$arl_job <- list(
    scenario = job$scenario,
    method = "bootstrap",
    n1 = as.integer(job$n1),
    n2 = as.integer(job$n2),
    statistic = unname(statistic_names[job$statistic])
  )
  job_env$arl_target <- target_ARL
  job_env$arl_dir <- arl_dir
  job_env$arl_output_dir <- output_dir
  job_env$arl_reuse_results <- reuse_results
  job_env$arl_run <- arl_run

  source(job$script, local = job_env)

}

cat("Total execution time:", format(Sys.time() - start0, digits = 3), "\n")
## When all work is finished, release the cluster if desired:
## parallel::stopCluster(cl)
## foreach::registerDoSEQ()
## rm(cl)
