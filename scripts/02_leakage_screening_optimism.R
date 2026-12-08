library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

# High-dimensional pure-null / weak-signal simulation (n = 90 samples, p = 400 predictors)
n_obs <- 90L
n_pred <- 400L

X <- matrix(rnorm(n_obs * n_pred), nrow = n_obs, ncol = n_pred)
colnames(X) <- sprintf("FEAT_%03d", seq_len(n_pred))

# Only 8 weak true effects; remaining 392 features are noise
beta_true <- c(rep(0.35, 8L), rep(0, n_pred - 8L))
y_cont <- as.numeric(X %*% beta_true + rnorm(n_obs, sd = 1.5))

# 1. Leaky screening: select top 25 features correlated with y across ALL samples before CV
cor_all <- abs(as.numeric(cor(X, y_cont)))
top25_leaky <- order(cor_all, decreasing = TRUE)[1:25]

k_folds <- 5L
folds <- sample(rep(seq_len(k_folds), length.out = n_obs))

oof_leaky <- numeric(n_obs)
oof_nested <- numeric(n_obs)

for (f in seq_len(k_folds)) {
  tr <- which(folds != f)
  te <- which(folds == f)

  # Leaky path uses pre-selected top25_leaky columns
  cv_leaky <- cv.glmnet(x = scale(X[tr, top25_leaky, drop = FALSE]), y = y_cont[tr], alpha = 1, nfolds = 5)
  oof_leaky[te] <- as.numeric(predict(cv_leaky, newx = scale(X[te, top25_leaky, drop = FALSE]), s = "lambda.min"))

  # Nested path selects top 25 features strictly inside training fold tr
  cor_tr <- abs(as.numeric(cor(X[tr, , drop = FALSE], y_cont[tr])))
  top25_tr <- order(cor_tr, decreasing = TRUE)[1:25]
  tr_means <- colMeans(X[tr, top25_tr, drop = FALSE])
  tr_sds   <- apply(X[tr, top25_tr, drop = FALSE], 2, sd)
  tr_sds[tr_sds == 0 | is.na(tr_sds)] <- 1

  X_tr_sc <- scale(X[tr, top25_tr, drop = FALSE], center = tr_means, scale = tr_sds)
  X_te_sc <- scale(X[te, top25_tr, drop = FALSE], center = tr_means, scale = tr_sds)

  cv_nested <- cv.glmnet(x = X_tr_sc, y = y_cont[tr], alpha = 1, nfolds = 5)
  oof_nested[te] <- as.numeric(predict(cv_nested, newx = X_te_sc, s = "lambda.min"))
}

rmse_leaky  <- sqrt(mean((y_cont - oof_leaky)^2))
rmse_nested <- sqrt(mean((y_cont - oof_nested)^2))

r2_leaky  <- 1 - sum((y_cont - oof_leaky)^2) / sum((y_cont - mean(y_cont))^2)
r2_nested <- 1 - sum((y_cont - oof_nested)^2) / sum((y_cont - mean(y_cont))^2)

leak_tbl <- tibble(
  pipeline = c("Pre-CV Feature Screening (Leaky)", "Fold-Isolated Screening (Nested)"),
  n_samples = n_obs,
  n_total_features = n_pred,
  selected_features = 25L,
  cv_rmse = round(c(rmse_leaky, rmse_nested), 4),
  cv_r2 = round(c(r2_leaky, r2_nested), 4)
)

write_csv(leak_tbl, "results/screening_leakage_optimism.csv")
print(leak_tbl)

p_leak <- ggplot(leak_tbl, aes(x = pipeline, y = cv_rmse, fill = pipeline)) +
  geom_col(width = 0.5, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f (R2=%.2f)", cv_rmse, cv_r2)), vjust = -0.35, size = 3.5) +
  scale_y_continuous(limits = c(0, max(leak_tbl$cv_rmse) * 1.22)) +
  labs(
    title = "Feature-Screening Leakage: Pre-CV vs. Fold-Isolated Selection",
    subtitle = "High-dimensional regime (n = 90, p = 400) evaluating out-of-fold RMSE and R2",
    x = NULL,
    y = "Out-of-Fold RMSE"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/screening_leakage_rmse.png", plot = p_leak, width = 7.8, height = 4.8, dpi = 300)
