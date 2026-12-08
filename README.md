# Statistical Methods & Cross-Validation Bias Benchmark in R

Reproducible simulation and benchmarking suite in R examining **multiple-testing trade-offs** (`unadjusted` vs. `BH FDR` vs. `Bonferroni`), **feature-screening data leakage** (`pre-CV` vs. `fold-isolated`), **sample-size scaling (`p/n` ratio)** in regularized regression, and **cross-validation fold-count variance** (`k = 3, 5, 10`).

## Scientific Focus & Key Takeaways

* **False Discovery Control vs. Power:** Quantifies how raw p-value cutoffs inflate false discoveries under high feature counts, while Bonferroni vs. Benjamini-Hochberg FDR balances strict familywise error against discovery power.
* **Leakage & Optimism Bias:** Demonstrates why selecting features outside cross-validation folds distorts out-of-fold error and R-squared estimates in high-dimensional (`p > n`) settings.
* **Sample Size & Fold Stability:** Tracks out-of-fold predictive accuracy as `p/n` shifts and compares error variance across `k`-fold splits across repeated random seeds.

## Pipeline Modules

* `scripts/run_all.R` — Runs all benchmark scripts sequentially with timing and failure checks.
* `scripts/01_multiple_testing_fdr_vs_bonferroni.R` — Simulates multi-run testing across 1,500 features (`results/multiple_testing_benchmark.csv`, `results/multiple_testing_fdr_vs_power.png`).
* `scripts/02_leakage_screening_optimism.R` — Compares pre-CV vs. fold-isolated feature screening (`results/screening_leakage_optimism.csv`, `results/screening_leakage_rmse.png`).
* `scripts/03_sample_size_regularization_curve.R` — Evaluates elastic-net out-of-fold R2 across sample sizes `50..400` (`results/sample_size_learning_curve.csv`, `results/sample_size_r2_curve.png`).
* `scripts/04_fold_count_variance_audit.R` — Audits out-of-fold RMSE dispersion across `3-fold`, `5-fold`, and `10-fold` CV (`results/cv_fold_count_stability.csv`, `results/cv_fold_count_boxplot.png`).

## Methodological Safeguards & Caveats

* Uses controlled Monte Carlo simulations with fixed seeds so ground-truth signal vs. null structure is known and repeatable.
* Results characterize statistical estimator behavior under specific synthetic regimes rather than empirical claims for any single biological dataset.

## Reproducibility

    Rscript scripts/run_all.R
