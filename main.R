## Comparison of classical and resampling methods for confidence intervals and
## hypothesis tests -- complete simulation.
##
## Run from the project folder:
##   Rscript main.R           full study (N_SIM = 1000, N_PERM = 4999)
##   Rscript main.R --quick   fast check (100 datasets, 999 permutations),
##                            written to output/quick/
##
## R packages: ggplot2 (plots); parallel (base R, used outside Windows).

for (f in c("config.R", "data_generation.R", "hypothesis_tests.R",
            "simulation.R", "test_results.R")) {
  source(file.path("R", f))
}

## confidence interval methods (Dachi's part); the file defines CI_METHODS
CI_METHODS <- list()
if (file.exists(file.path("R", "ci_methods.R"))) source(file.path("R", "ci_methods.R"))
if (length(CI_METHODS) == 0) message("No CI methods found in R/ci_methods.R: running the tests only.")

quick   <- "--quick" %in% commandArgs(trailingOnly = TRUE)
n_sim   <- if (quick) 100 else N_SIM
n_perm  <- if (quick) 999 else N_PERM
out_dir <- if (quick) file.path(OUTPUT_DIR, "quick") else OUTPUT_DIR
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

time <- system.time(
  results <- run_simulation(CI_METHODS, n_sim = n_sim, n_perm = n_perm)
)
results$settings$runtime_sec <- time[["elapsed"]]
cat(sprintf("Simulation finished in %.0f s.\n", time[["elapsed"]]))

saveRDS(results, file.path(out_dir, "simulation_results.rds"))
write.csv(results$test_summary, file.path(out_dir, "test_summary.csv"), row.names = FALSE)
if (!is.null(results$ci_summary)) {
  write.csv(results$ci_summary, file.path(out_dir, "ci_summary.csv"), row.names = FALSE)
}

## test results: Type I error and power
make_test_tables(results$test_summary, file.path(out_dir, "tables"), n_sim)
make_test_plots(results$test_summary, file.path(out_dir, "figures"), n_sim)

## CI results: coverage and width (Dachi's part, if present)
if (exists("make_ci_tables")) make_ci_tables(results$ci_summary, file.path(out_dir, "tables"), n_sim)
if (exists("make_ci_plots"))  make_ci_plots(results$ci_summary, file.path(out_dir, "figures"), n_sim)

print(results$test_summary, row.names = FALSE, digits = 3)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
