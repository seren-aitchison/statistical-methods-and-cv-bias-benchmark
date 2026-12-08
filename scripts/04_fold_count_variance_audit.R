library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

# Audit RMSE stability across 3-fold, 5-fold, and 10-fold CV across 20 random seeds
n_obs <- 140L
n_pred <- 80L
X <- matrix(rnorm(n_obs * n_pred), nrow = n_obs, ncol = n_pred)
beta <- c(rep(0.4, 10L), rep(0, n_pred - 10L))
y <- as.numeric(X %*% beta + rnorm(n_obs, sd = 1.2))

fold_counts <- c(3L, 5L, 10L)
seeds <- 1:20

fc_runs <- map_dfr(fold_counts, function(k_val) {
  map_dfr(seeds, function(sd_val) {
    set.seed(sd_val)
    f_assign <- sample(rep(seq_len(k_val), length.out = n_obs))
    preds <- numeric(n_obs)

    for (f in seq_len(k_val)) {
      tr <- which(f_assign != f)
      te <- which(f_assign == f)

      mu <- colMeans(X[tr, , drop = FALSE])
      sc <- apply(X[tr, , drop = FALSE], 2, sd)
      sc[sc == 0 | is.na(sc)] <- 1

      cv_m <- cv.glmnet(
        x = scale(X[tr, , drop = FALSE], center = mu, scale = sc),
        y = y[tr],
        alpha = 1,
        nfolds = min(5L, length(tr))
      )
      preds[te] <- as.numeric(predict(cv_m, newx = scale(X[te, , drop = FALSE], center = mu, scale = sc), s = "lambda.min"))
    }

    tibble(
      k_folds = k_val,
      seed = sd_val,
      rmse = sqrt(mean((y - preds)^2))
    )
  })
})

fc_summary <- fc_runs %>%
  group_by(k_folds) %>%
  summarise(
    mean_rmse = round(mean(rmse), 4),
    sd_rmse = round(sd(rmse), 4),
    iqr_rmse = round(IQR(rmse), 4),
    .groups = "drop"
  )

write_csv(fc_summary, "results/cv_fold_count_stability.csv")
print(fc_summary)

p_fc <- ggplot(fc_runs, aes(x = factor(k_folds), y = rmse, fill = factor(k_folds))) +
  geom_boxplot(alpha = 0.75, show.legend = FALSE) +
  labs(
    title = "Out-of-Fold RMSE Variability Across CV Fold Counts",
    subtitle = "20 random fold assignments per k-fold setting (n = 140, p = 80)",
    x = "Number of Cross-Validation Folds (k)",
    y = "Out-of-Fold RMSE"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/cv_fold_count_boxplot.png", plot = p_fc, width = 7.8, height = 4.8, dpi = 300)
