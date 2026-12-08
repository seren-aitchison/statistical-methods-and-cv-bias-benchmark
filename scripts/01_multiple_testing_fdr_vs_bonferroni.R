library(tidyverse)

dir.create("results", showWarnings = FALSE)
set.seed(42)

# Simulate 1,500 features: first 120 have true signal, remaining 1,380 are pure null
n_features <- 1500L
n_true <- 120L
is_true_signal <- c(rep(TRUE, n_true), rep(FALSE, n_features - n_true))

n_per_group <- 25L
n_sim_runs <- 50L

run_summary <- map_dfr(seq_len(n_sim_runs), function(r) {
  # Signal features have shifted mean in group B
  shift_vec <- if_else(is_true_signal, rnorm(n_features, mean = 1.35, sd = 0.35), 0)
  mat_a <- matrix(rnorm(n_per_group * n_features), nrow = n_per_group, ncol = n_features)
  mat_b <- matrix(rnorm(n_per_group * n_features), nrow = n_per_group, ncol = n_features) +
    matrix(shift_vec, nrow = n_per_group, ncol = n_features, byrow = TRUE)

  p_vals <- map_dbl(seq_len(n_features), function(j) {
    t.test(mat_a[, j], mat_b[, j], var.equal = FALSE)$p.value
  })

  p_raw_sig  <- p_vals < 0.05
  p_bh_sig   <- p.adjust(p_vals, method = "BH") < 0.05
  p_bonf_sig <- p.adjust(p_vals, method = "bonferroni") < 0.05

  calc_rates <- function(call_vec, method_label) {
    tp <- sum(call_vec & is_true_signal)
    fp <- sum(call_vec & !is_true_signal)
    n_calls <- sum(call_vec)
    tibble(
      run = r,
      method = method_label,
      empirical_fdr = if (n_calls > 0) fp / n_calls else 0,
      empirical_power = tp / n_true,
      n_discoveries = n_calls
    )
  }

  bind_rows(
    calc_rates(p_raw_sig, "Unadjusted (p < 0.05)"),
    calc_rates(p_bh_sig, "BH FDR (< 0.05)"),
    calc_rates(p_bonf_sig, "Bonferroni (< 0.05)")
  )
})

mt_summary <- run_summary %>%
  group_by(method) %>%
  summarise(
    mean_empirical_fdr = round(mean(empirical_fdr), 4),
    mean_power = round(mean(empirical_power), 4),
    mean_discoveries = round(mean(n_discoveries), 1),
    .groups = "drop"
  )

write_csv(mt_summary, "results/multiple_testing_benchmark.csv")
print(mt_summary)

p_mt <- mt_summary %>%
  select(method, mean_empirical_fdr, mean_power) %>%
  pivot_longer(cols = -method, names_to = "metric", values_to = "rate") %>%
  ggplot(aes(x = method, y = rate * 100, fill = metric)) +
  geom_col(position = position_dodge(width = 0.65), width = 0.55) +
  geom_text(
    aes(label = sprintf("%.1f%%", rate * 100)),
    position = position_dodge(width = 0.65),
    vjust = -0.35,
    size = 3.3
  ) +
  scale_y_continuous(limits = c(0, 105)) +
  labs(
    title = "Multiple Testing Trade-Off: Empirical FDR vs. Statistical Power",
    subtitle = sprintf("Averaged across %d simulation runs (1,500 features; 120 true signal features)", n_sim_runs),
    x = NULL,
    y = "Rate (%)",
    fill = "Metric"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/multiple_testing_fdr_vs_power.png", plot = p_mt, width = 8.2, height = 5.0, dpi = 300)
