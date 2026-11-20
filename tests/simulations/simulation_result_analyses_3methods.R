#!/usr/bin/env Rscript
# simulation_result_analyses_3methods.R
# Same as simulation_result_analyses.R, but only for three methods:
#   LM, QuASAR2, QuASAR_GLM_fast
# Reads all per-method RDS results, computes power/FPR/empirical-FDR averaged across seeds for each
# (N, M, delta) condition, and saves slide-ready PNGs (16:9, large fonts), a summary, timings and
# M recovery.
#
# Usage:
#   Rscript simulation_result_analyses_3methods.R <results_root_dir> <out_dir>
# Writes into <out_dir>: power_*.png, fdr_*.png, M_recovery_ratio.png, M_recovery.png,
# timing_by_condition.png, timing_overall.png, summary.rds, timing.csv, M_recovery.csv

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2)
  stop("Usage: Rscript simulation_result_analyses_3methods.R <results_root_dir> <out_dir>")

res_dir <- args[1]
out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
# slide size (16:9) and resolution of every PNG
png_width <- 13.33
png_height <- 7.5
png_dpi <- 200
# x axis for M: "even" = one equal step per simulated M value (easiest to read),
#               "log"  = log scale (distances reflect the ratio between M values)
M_SPACING <- "even"
fdr_alpha <- 0.1   # must match what was used at fit time

# the methods to keep
keep_methods <- c("LM", "QuASAR2", "QuASAR_GLM_fast")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

# ============================================================
# 1.  LOAD ALL RESULTS
# ============================================================
rds_files <- list.files(res_dir, pattern = "\\.rds$",
                        recursive = TRUE, full.names = TRUE)
message(sprintf("Found %d RDS files under %s", length(rds_files), res_dir))

all_res <- lapply(rds_files, function(f) {
  obj <- readRDS(f)

  # raw sim data files and earlier summaries have no 'results' slot -- skip them
  if (!is.list(obj) || !"results" %in% names(obj)) return(NULL)

  res <- obj$results
  # skip result files of the methods we are not plotting
  if (!any(res$method %in% keep_methods)) return(NULL)

  params <- obj$sim_params
  if (!is.null(params)) {
    res$seed        <- params$seed
    res$N_lo        <- params$N_lo
    res$N_hi        <- params$N_hi
    res$M_val       <- params$M
    res$delta_val   <- params$delta
    res$elapsed_sec <- obj$elapsed_sec   # NA if missing (old files)
  }

  list(results = res, M_estimates = obj$M_estimates)
})

all_res         <- Filter(Negate(is.null), all_res)
res_long        <- bind_rows(lapply(all_res, `[[`, "results")) %>%
  filter(method %in% keep_methods)
M_estimates_all <- bind_rows(Filter(Negate(is.null), lapply(all_res, `[[`, "M_estimates")))
if (nrow(M_estimates_all) > 0)
  M_estimates_all <- M_estimates_all %>% filter(method %in% keep_methods)

if (nrow(res_long) == 0)
  stop("No result files for ", paste(keep_methods, collapse = ", "), " found.")

message(sprintf(
  "Loaded %d rows from %d files. Methods: %s",
  nrow(res_long),
  length(all_res),
  paste(unique(res_long$method), collapse = ", ")
))

# ============================================================
# 2.  COMPUTE POWER / FPR PER (method, test, seed, condition)
# ============================================================
compute_metrics <- function(padj, truth_pos, alpha = fdr_alpha) {
  called <- !is.na(padj) & padj < alpha
  tp     <- sum( called &  truth_pos, na.rm = TRUE)
  fp     <- sum( called & !truth_pos, na.rm = TRUE)
  fn     <- sum(!called &  truth_pos, na.rm = TRUE)
  tn     <- sum(!called & !truth_pos, na.rm = TRUE)
  data.frame(
    power         = if ((tp + fn) > 0) tp / (tp + fn) else NA_real_,
    fpr           = if ((fp + tn) > 0) fp / (fp + tn) else NA_real_,
    empirical_fdr = if ((tp + fp) > 0) fp / (tp + fp) else NA_real_,
    n_called      = sum(called),
    tp = tp, fp = fp
  )
}

per_seed <- res_long %>%
  group_by(method, test, seed, N_lo, N_hi, M_val, delta_val) %>%
  summarise(
    compute_metrics(padj, truth_pos),
    .groups = "drop"
  )

# ============================================================
# 3.  AVERAGE ACROSS SEEDS  (mean +/- sd)
# ============================================================
summary_df <- per_seed %>%
  group_by(method, test, N_lo, N_hi, M_val, delta_val) %>%
  summarise(
    n_seeds    = n(),
    power_mean = mean(power,         na.rm = TRUE),
    power_sd   = sd(power,           na.rm = TRUE),
    fpr_mean   = mean(fpr,           na.rm = TRUE),
    fpr_sd     = sd(fpr,             na.rm = TRUE),
    efdr_mean  = mean(empirical_fdr, na.rm = TRUE),
    efdr_sd    = sd(empirical_fdr,   na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(N_label = paste0("N [", N_lo, ",", N_hi, "]"))

saveRDS(summary_df, file.path(out_dir, "summary.rds"))
message("Summary saved: ", file.path(out_dir, "summary.rds"))

# ============================================================
# 3b.  TIMING SUMMARY
# ============================================================
timing_df <- res_long %>%
  select(method, seed, N_lo, N_hi, M_val, delta_val, elapsed_sec) %>%
  distinct() %>%
  group_by(method, N_lo, N_hi, M_val, delta_val) %>%
  summarise(
    n_seeds          = n(),
    elapsed_mean_sec = mean(elapsed_sec, na.rm = TRUE),
    elapsed_sd_sec   = sd(elapsed_sec,   na.rm = TRUE),
    elapsed_min_sec  = min(elapsed_sec,  na.rm = TRUE),
    elapsed_max_sec  = max(elapsed_sec,  na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(N_label = paste0("N [", N_lo, ",", N_hi, "]"))

timing_csv <- file.path(out_dir, "timing.csv")
write.csv(timing_df, timing_csv, row.names = FALSE)
message("Timing saved: ", timing_csv)
print(timing_df)

# ============================================================
# 3c.  M RECOVERY SUMMARY
# ============================================================
if (nrow(M_estimates_all) > 0) {
  M_summary <- M_estimates_all %>%
    filter(!is.na(M_est), is.finite(M_est), M_est > 0) %>%
    group_by(method, M_true, estimate_level) %>%
    summarise(
      n_estimates  = n(),
      median_M_est = median(M_est),
      mean_M_est   = mean(M_est),
      q25          = quantile(M_est, 0.25),
      q75          = quantile(M_est, 0.75),
      median_ratio = median(M_est) / first(M_true),
      .groups = "drop"
    )
  M_csv <- file.path(out_dir, "M_recovery.csv")
  write.csv(M_summary, M_csv, row.names = FALSE)
  message("M recovery summary saved: ", M_csv)
  print(M_summary)
} else {
  message("No M estimates found -- skipping M recovery summary.")
  M_summary <- NULL
}

method_colors <- c(
  "LM"              = "#984EA3",
  "QuASAR2"         = "#4DAF4A",
  "QuASAR_GLM_fast" = "#FF7F00",
  "QuASAR_GLM"      = "#377EB8",
  "QuASAR2CR"       = "#E41A1C"
)

# large fonts for slides
base_theme <- theme_bw(base_size = 22) +
  theme(
    plot.title       = element_text(size = 24, face = "bold"),
    axis.title       = element_text(size = 22),
    axis.text        = element_text(size = 18),
    strip.text       = element_text(size = 20),
    strip.background = element_rect(fill = "grey92"),
    legend.text      = element_text(size = 20),
    legend.key.width = unit(1.6, "cm"),
    legend.position  = "bottom",
    legend.title     = element_blank(),
    plot.caption     = element_text(size = 15, color = "grey35"),
    panel.grid.minor = element_blank()
  )

# position of each M value on the x axis: largest M (least noisy) on the left, noisier to the right
m_levels <- sort(unique(summary_df$M_val), decreasing = TRUE)
m_pos <- function(M) if (M_SPACING == "log") -log10(M) else match(M, m_levels)

# file-name friendly version of a label, e.g. "ASE (intercept)" -> "ASE_intercept"
slug <- function(x) gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", x))

# Generic panel: mean line + +/-1 SD ribbon, x = M (reversed: noisier to the right), facets = delta
make_panel <- function(df, y_mean, y_sd, y_lab, h_line = NULL) {
  df$ymn <- df[[y_mean]]
  df$ysd <- df[[y_sd]]
  df$xpos <- m_pos(df$M_val)
  df$method <- factor(df$method, levels = intersect(names(method_colors), unique(df$method)))
  p <- ggplot(df, aes(x = xpos, y = ymn, color = method, fill = method, group = method)) +
    geom_ribbon(aes(ymin = pmax(ymn - ysd, 0), ymax = pmin(ymn + ysd, 1)),
                alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.6) +
    geom_point(size = 4) +
    facet_wrap(~ delta_val, nrow = 1,
               labeller = labeller(delta_val = function(x) paste("delta =", x))) +
    scale_x_continuous(breaks = m_pos(m_levels), labels = m_levels) +
    scale_color_manual(values = method_colors) +
    scale_fill_manual(values = method_colors) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
    labs(x = "M (overdispersion), noisier to the right", y = y_lab,
         caption = paste0("Mean +/- 1 SD across seeds  |  FDR threshold = ", fdr_alpha)) +
    base_theme
  if (!is.null(h_line))
    p <- p + geom_hline(yintercept = h_line, linetype = "dashed", color = "grey40")
  p
}
save_png <- function(p, name) {
  f <- file.path(out_dir, name)
  ggsave(f, p, width = png_width, height = png_height, dpi = png_dpi)
  message("Saved: ", f)
}

for (test_label in unique(summary_df$test)) {
  for (N_lab in unique(summary_df$N_label)) {
    sub <- summary_df %>%
      filter(test == test_label, N_label == N_lab)
    if (nrow(sub) == 0) next
    tag <- paste0(slug(test_label), "_", slug(N_lab))
    cov <- sub("^N ", "coverage ", N_lab)

    p_pow <- make_panel(sub, "power_mean", "power_sd", "Power") +
      ggtitle(paste0(test_label, ": power by overdispersion (", cov, ")"))
    save_png(p_pow, paste0("power_", tag, ".png"))

    p_fdr <- make_panel(sub, "efdr_mean", "efdr_sd", "Empirical FDR", h_line = fdr_alpha) +
      ggtitle(paste0(test_label, ": empirical FDR by overdispersion (", cov, ")"))
    save_png(p_fdr, paste0("fdr_", tag, ".png"))
  }
}

# ---- M recovery boxplot (final page; LM does not estimate M) -----------------
if (nrow(M_estimates_all) > 0) {

  M_methods <- intersect(names(method_colors), unique(M_estimates_all$method))

  M_plot_df <- M_estimates_all %>%
    filter(!is.na(M_est), is.finite(M_est), M_est > 0, method %in% M_methods) %>%
    mutate(
      method  = factor(method, levels = M_methods),
      ratio   = M_est / M_true,
      M_f     = factor(M_true, levels = sort(unique(M_true), decreasing = TRUE)),
      M_label = factor(paste0("True M = ", M_true),
                       levels = paste0("True M = ", sort(unique(M_true))))
    )

  # (a) main plot: estimated / true M, all conditions in one panel on one scale
  ratio_lim <- c(0.25, 4)
  n_out <- M_plot_df %>%
    group_by(method) %>%
    summarise(n_out = sum(ratio < ratio_lim[1] | ratio > ratio_lim[2]), n = n(), .groups = "drop")
  out_note <- paste(sprintf("%s: %d of %d", n_out$method, n_out$n_out, n_out$n), collapse = "; ")
  p_ratio <- ggplot(M_plot_df, aes(x = M_f, y = ratio, fill = method)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey30", linewidth = 0.8) +
    geom_boxplot(outlier.alpha = 0.2, outlier.size = 1, color = "grey25",
                 linewidth = 0.5, width = 0.7, position = position_dodge(width = 0.8)) +
    scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25x", "0.5x", "1x", "2x", "4x")) +
    coord_cartesian(ylim = ratio_lim) +
    scale_fill_manual(values = method_colors) +
    labs(
      x        = "True M (overdispersion), noisier to the right",
      y        = "Estimated M / true M",
      title    = "M recovery - estimated relative to true overdispersion",
      subtitle = "Dashed line = perfect recovery  |  above 1 = overdispersion underestimated",
      caption  = paste0("Estimates outside 0.25x-4x (not shown): ", out_note)
    ) +
    base_theme
  save_png(p_ratio, "M_recovery_ratio.png")

  # (b) absolute values, one panel per true M, each panel with its own y axis.
  # Points beyond the whiskers (1.5 x IQR, on the log scale) are left out so each panel zooms on the
  # boxes; the tail is shown and counted in M_recovery_ratio.png.
  M_box_df <- M_plot_df %>%
    group_by(method, M_true) %>%
    mutate(
      lq = quantile(log10(M_est), 0.25),
      uq = quantile(log10(M_est), 0.75),
      inside = log10(M_est) >= lq - 1.5 * (uq - lq) & log10(M_est) <= uq + 1.5 * (uq - lq)
    ) %>%
    ungroup() %>%
    filter(inside)
  p_M <- ggplot(M_box_df, aes(x = method, y = M_est, fill = method)) +
    geom_boxplot(outlier.shape = NA, color = "grey25", linewidth = 0.5, width = 0.65) +
    geom_hline(aes(yintercept = M_true), linetype = "dashed", color = "grey30", linewidth = 0.8) +
    facet_wrap(~ M_label, nrow = 2, scales = "free_y") +
    scale_y_log10() +
    scale_fill_manual(values = method_colors) +
    labs(
      x        = NULL,
      y        = "Estimated M  (log scale)",
      title    = "M recovery - estimated vs true overdispersion",
      subtitle = "Dashed line = true simulated M  |  each panel has its own y axis",
      caption  = paste("Outliers beyond 1.5 x IQR not shown (see M_recovery_ratio.png)",
                       " |  LM does not estimate M")
    ) +
    base_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

  save_png(p_M, "M_recovery.png")
}

# ---- run time bar plots --------------------------------------------------------
time_df <- timing_df %>%
  filter(method %in% names(method_colors)) %>%
  mutate(
    minutes    = elapsed_mean_sec / 60,
    minutes_sd = elapsed_sd_sec / 60,
    M_f        = factor(M_val, levels = sort(unique(M_val), decreasing = TRUE)),
    method     = factor(method, levels = intersect(names(method_colors), unique(method)))
  )

# per condition: one group of bars per M, one panel per delta
p_time <- ggplot(time_df, aes(x = M_f, y = minutes, fill = method)) +
  geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  geom_errorbar(aes(ymin = pmax(minutes - minutes_sd, 0), ymax = minutes + minutes_sd),
                position = position_dodge(width = 0.85), width = 0.3, linewidth = 0.6) +
  facet_wrap(~ delta_val, nrow = 1,
             labeller = labeller(delta_val = function(x) paste("delta =", x))) +
  scale_fill_manual(values = method_colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "M (overdispersion), noisier to the right", y = "Minutes per simulated dataset",
       title = "Run time by simulation condition",
       caption = "Mean +/- 1 SD across seeds") +
  base_theme
save_png(p_time, "timing_by_condition.png")

# overall: average over all conditions, one bar per method
time_overall <- time_df %>%
  group_by(method) %>%
  summarise(sd_between = sd(minutes), minutes = mean(minutes), .groups = "drop")
p_time_all <- ggplot(time_overall, aes(x = method, y = minutes, fill = method)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.1f min", minutes)), vjust = -0.5, size = 7) +
  scale_fill_manual(values = method_colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Minutes per simulated dataset",
       title = "Average run time across all simulation conditions",
       caption = "Mean over conditions of the per-condition mean run time") +
  base_theme +
  theme(legend.position = "none")
save_png(p_time_all, "timing_overall.png")

