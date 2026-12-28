s <- Sys.time()
print(s)

# pattern_to_run <- "^1B_l1std_boot_150_100.*\\.R$"
pattern_to_run <- "^1A.*\\.R$"

arl_dir <- "R/ARL/v2"

arl_output_dir <- "results/ARL/v2"

arl_target <- 200

arl_reuse_results <- TRUE

arl_run <- list(
  calibration = FALSE,
  ARL1 = TRUE,
  results = TRUE
)

## Select Scenario 1A scripts

scripts <- list.files(
  path = file.path(arl_dir, "scenarios"),
  pattern = pattern_to_run,
  full.names = TRUE
)

print(scripts)

## Execute simulations

for (script in scripts) {
 
  cat("\n--- Running:", basename(script), "---\n")
 
  source(script)
 
}

e <- Sys.time()
print(e)
print(e-s)
