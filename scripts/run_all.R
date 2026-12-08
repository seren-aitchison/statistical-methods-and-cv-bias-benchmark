pipeline_scripts <- c(
  "scripts/01_multiple_testing_fdr_vs_bonferroni.R",
  "scripts/02_leakage_screening_optimism.R",
  "scripts/03_sample_size_regularization_curve.R",
  "scripts/04_fold_count_variance_audit.R"
)

for (scr in pipeline_scripts) {
  message("=== Running: ", scr, " ===")
  t0 <- proc.time()
  status <- system2("Rscript", args = scr)
  elapsed <- (proc.time() - t0)[["elapsed"]]
  if (!identical(status, 0L)) {
    stop("Pipeline failed on script: ", scr, " (exit status ", status, ")", call. = FALSE)
  }
  message(sprintf("Completed %s in %.2fs\n", scr, elapsed))
}

message("All statistical methods and CV bias benchmark scripts completed successfully.")
