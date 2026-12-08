library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

# Benchmark out-of-fold R2 across sample sizes n = c(50, 100, 200, 400) with p = 150 features
sample_sizes <- c(50L, 100L, 200L, 400L)
n_feat <- 150L
beta_vec <- c(rep(0.45, 12L), rep(0, n_feat - 12L))

n_curve_tbl <- map_dfr(sample_sizes, function(n_sz) {
  X_s <- matrix(rnorm(n_sz * n_feat), nrow = n_sz, ncol = n_feat)
  y_s <- as.numeric(X_s %*% beta_vec + rnorm(n_sz, sd = 1.4))

  k_f <- 5L
  f_vec <- sample(rep(seq_len(k_f), length.out = n_sz))
  oof_pred <- numeric(n_sz)

  for (f in seq_len(k_f)) {
    tr <- which(f_vec != f)
    te <- which(f_vec == f)

    m_tr <- colMeans(X_s[tr, , drop = FALSE])
    s_tr <- apply(X_s[tr, , drop = FALSE], 2, sd)
    s_tr[s_tr == 0 | is.na(s_tr)] <- 1

    X_tr_s <- scale(X_s[tr, , drop = FALSE], center = m_tr, scale = s_tr)
    X_te_s <- scale(X_s[te, , drop = FALSE], center = m_tr, scale = s_tr)

    fit_cv <- cv.glmnet(x = X_tr_s, y = y_s[tr], alpha = 0.5, nfolds = 5)
    oof_pred[te] <- as.numeric(predict(fit_cv, newx = X_te_s, s = "lambda.min"))
  }

  r2_val <- 1 - sum((y_s - oof_pred)^2) / sum((y_s - mean(y_s))^2)
  rmse_val <- sqrt(mean((y_s - oof_pred)^2))

  tibble(
    sample_size = n_sz,
    p_to_n_ratio = round(n_feat / n_sz, 2),
    oof_rmse = round(rmse_val, 4),
    oof_r2 = round(r2_val, 4)
  )
})

write_csv(n_curve_tbl, "results/sample_size_learning_curve.csv")
print(n_curve_tbl)

p_lc <- ggplot(n_curve_tbl, aes(x = sample_size, y = oof_r2)) +
  geom_line(linewidth = 1.0, color = "#2b5c8f") +
  geom_point(size = 2.8, color = "#d95f02") +
  scale_x_continuous(breaks = sample_sizes) +
  labs(
    title = "Out-of-Fold R2 Across Sample Sizes (p = 150 Predictors)",
    subtitle = "Elastic-net (alpha = 0.5) performance as p/n ratio decreases from 3.00 to 0.38",
    x = "Training Cohort Sample Size (n)",
    y = "Out-of-Fold R2"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/sample_size_r2_curve.png", plot = p_lc, width = 7.8, height = 4.8, dpi = 300)
