# Statistical Methods & Cross-Validation Bias Benchmark in R

Controlled R simulation suite quantifying **multiple-testing trade-offs** (`unadjusted` vs. `BH FDR` vs. `Bonferroni`), **feature-screening data leakage** (`pre-CV` vs. `fold-isolated`), **sample-size scaling (`p/n` ratio)** in regularized regression, and **cross-validation fold-count variance** (`k = 3, 5, 10`).

## Scientific Focus & Key Takeaways

* **Discovery Power vs. False Discovery Control:** Contrasts raw p-value thresholds against Benjamini-Hochberg FDR and Bonferroni across repeated high-dimensional runs with known ground-truth signal and null features.
* **Leakage & Optimism Bias:** Demonstrates how selecting features outside resampling folds inflates apparent predictive performance when `p > n`.
* **Sample Size & Resampling Stability:** Benchmarks elastic-net out-of-fold R-squared across sample sizes (`n = 50..400`, `p = 150`) and measures RMSE dispersion across repeated seeds for `3-fold`, `5-fold`, and `10-fold` cross-validation.

## Pipeline Modules

* `scripts/run_all.R` — Runs all benchmark scripts sequentially with timing and non-zero exit checks.
* `scripts/01_multiple_testing_fdr_vs_bonferroni.R` — Simulates multi-run testing across 1,500 features (`results/multiple_testing_benchmark.csv`, `results/multiple_testing_fdr_vs_power.png`).
* `scripts/02_leakage_screening_optimism.R` — Compares pre-CV vs. fold-isolated screening (`results/screening_leakage_optimism.csv`, `results/screening_leakage_rmse.png`).
* `scripts/03_sample_size_regularization_curve.R` — Evaluates elastic-net out-of-fold R2 across sample sizes `50..400` (`results/sample_size_learning_curve.csv`, `results/sample_size_r2_curve.png`).
* `scripts/04_fold_count_variance_audit.R` — Audits out-of-fold RMSE variability across `3-fold`, `5-fold`, and `10-fold` CV (`results/cv_fold_count_stability.csv`, `results/cv_fold_count_boxplot.png`).

## Methodological Safeguards & Caveats

* Uses deterministic seeds (`set.seed(42)`) across synthetic ground-truth benchmarks so estimator bias and variance are isolated cleanly.
* Findings characterize statistical behavior under defined simulation regimes rather than empirical claims for a specific assay or cohort.

## Reproducibility

    Rscript scripts/run_all.R
