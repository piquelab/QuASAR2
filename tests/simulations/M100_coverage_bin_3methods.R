# M100_coverage_bin_3methods.R
# Purpose:
#   For simulations with true M = 100 and coverage range 20-1000:
#     1. Load results from LM, QuASAR2 and QuASAR_GLM_fast.
#     2. Match each result to its simulated SNP-level mean coverage.
#     3. Bin SNPs into approximately log2-spaced coverage bins.
#     4. Compute power and empirical FDR within each bin.
#     5. Average performance across simulation seeds.
#     6. Save a summary table and slide-ready PNGs (16:9, large fonts).
#
# Usage:  Rscript M100_coverage_bin_3methods.R  [results_dir]  [out_dir]
# Writes into out_dir: coverage_power_*.png, coverage_fdr_*.png, coverage_summary.csv
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# ---- settings ----------------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else "/rs/rs_grp_scaipgenetic/QuASAR2/tests/simulations/results"
out_dir <- if (length(args) >= 2) args[2] else file.path(res_dir, "plots_M100_coverage_LM_QuASAR2_GLMfast")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
# slide size (16:9) and resolution of every PNG
png_width <- 13.33
png_height <- 7.5
png_dpi <- 200
alpha <- 0.10
M_TRUE <- 100       # simulated overdispersion to plot
N_LO <- 20          # coverage range of the simulations to plot
N_HI <- 1000
# result folders of the three methods (method label in the files: QuASAR_GLM_fast, QuASAR2, LM)
method_dirs <- c("GLMfast", "Q2", "LM")

# ============================================================
# 1. LOAD TRUTH TABLES FOR THE CHOSEN CONDITION
# ============================================================
truth_all <- bind_rows(lapply(
  list.files(file.path(res_dir, "data"), "\\.rds$", full.names = TRUE),
  function(f) {
    x <- readRDS(f)
    p <- x$sim_params

    if (is.null(p) || p$M != M_TRUE || p$N_lo != N_LO || p$N_hi != N_HI)
      return(NULL)

    x$truth %>%
      select(identifier, mean_RA) %>%
      mutate(
        seed = p$seed,
        delta_val = p$delta
      )
  }
))

# log2-style coverage bins
breaks <- c(20, 40, 80, 160, 320, 640, 1001)
labels <- c("20-40", "40-80", "80-160",
            "160-320", "320-640", "640-1000")
midpoints <- c(30, 60, 120, 240, 480, 800)

truth_all <- truth_all %>%
  mutate(
    coverage_bin = cut(
      mean_RA,
      breaks = breaks,
      labels = labels,
      include.lowest = TRUE,
      right = FALSE
    ),
    coverage_midpoint = midpoints[as.integer(coverage_bin)]
  )

# ============================================================
# 2. LOAD THE THREE METHODS' RESULTS
# ============================================================
result_files <- unlist(lapply(
  file.path(res_dir, method_dirs),
  list.files,
  pattern = "\\.rds$",
  full.names = TRUE
))

res_long <- bind_rows(lapply(result_files, function(f) {
  x <- readRDS(f)
  p <- x$sim_params

  if (is.null(p) || p$M != M_TRUE || p$N_lo != N_LO || p$N_hi != N_HI)
    return(NULL)

  x$results %>%
    select(identifier, method, test, padj, truth_pos) %>%
    mutate(
      seed = p$seed,
      delta_val = p$delta
    )
}))
message("Methods loaded: ", paste(sort(unique(res_long$method)), collapse = ", "))

# Join SNP coverage onto method results
dat <- res_long %>%
  left_join(
    truth_all,
    by = c("identifier", "seed", "delta_val")
  ) %>%
  filter(!is.na(coverage_bin))

# ============================================================
# 3. COMPUTE POWER, FPR, EMPIRICAL FDR PER SEED/BIN
# ============================================================
metrics <- dat %>%
  mutate(called = !is.na(padj) & padj < alpha) %>%
  group_by(method, test, seed, delta_val,
           coverage_bin, coverage_midpoint) %>%
  summarise(
    tp = sum(called & truth_pos, na.rm = TRUE),
    fp = sum(called & !truth_pos, na.rm = TRUE),
    fn = sum(!called & truth_pos, na.rm = TRUE),
    tn = sum(!called & !truth_pos, na.rm = TRUE),

    power = ifelse(tp + fn > 0, tp / (tp + fn), NA_real_),
    efdr  = ifelse(tp + fp > 0, fp / (tp + fp), NA_real_),

    .groups = "drop"
  )

summary_df <- metrics %>%
  group_by(method, test, delta_val,
           coverage_bin, coverage_midpoint) %>%
  summarise(
    power_mean = mean(power, na.rm = TRUE),
    power_sd   = sd(power, na.rm = TRUE),
    efdr_mean  = mean(efdr, na.rm = TRUE),
    efdr_sd    = sd(efdr, na.rm = TRUE),
    n_seeds    = n(),
    .groups = "drop"
  )

write.csv(
  summary_df,
  file.path(out_dir, "coverage_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 4. PLOT
# ============================================================
method_colors <- c(
  "QuASAR_GLM_fast" = "#FF7F00",
  "QuASAR2"         = "#4DAF4A",
  "LM"              = "#984EA3"
)

make_plot <- function(df, mean_col, sd_col, ylab, hline = NULL) {
  df$y <- df[[mean_col]]
  df$s <- df[[sd_col]]

  p <- ggplot(df, aes(x = coverage_midpoint, y = y, color = method, fill = method, group = method)) +
    geom_ribbon(aes(ymin = pmax(y - s, 0), ymax = pmin(y + s, 1)), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.6) +
    geom_point(size = 4) +
    facet_wrap(~ delta_val, nrow = 1, labeller = labeller(delta_val = function(x) paste("delta =", x))) +
    scale_x_log10(breaks = midpoints, labels = labels) +
    scale_y_continuous(limits = c(0, 1), labels = scales::percent_format()) +
    scale_color_manual(values = method_colors) +
    scale_fill_manual(values = method_colors) +
    labs(x = "Mean coverage per SNP", y = ylab,
         caption = paste0("True M = ", M_TRUE, "  |  Mean +/- 1 SD across seeds  |  FDR threshold = ", alpha)) +
    theme_bw(base_size = 22) +
    theme(
      plot.title       = element_text(size = 24, face = "bold"),
      axis.title       = element_text(size = 22),
      axis.text        = element_text(size = 17),
      axis.text.x      = element_text(angle = 30, hjust = 1),
      strip.text       = element_text(size = 20),
      strip.background = element_rect(fill = "grey92"),
      legend.text      = element_text(size = 20),
      legend.key.width = unit(1.6, "cm"),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      plot.caption     = element_text(size = 15, color = "grey35"),
      panel.grid.minor = element_blank()
    )

  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", color = "grey40")
  p
}

# file-name friendly version of a label, e.g. "ASE (intercept)" -> "ASE_intercept"
slug <- function(x) gsub("^_|_$", "", gsub("[^A-Za-z0-9]+", "_", x))
save_png <- function(p, name) {
  f <- file.path(out_dir, name)
  ggsave(f, p, width = png_width, height = png_height, dpi = png_dpi)
  message("Saved: ", f)
}

for (tt in unique(summary_df$test)) {
  sub <- filter(summary_df, test == tt)

  p_power <- make_plot(sub, "power_mean", "power_sd", "Power") +
    ggtitle(paste(tt, "- power by coverage"))
  save_png(p_power, paste0("coverage_power_", slug(tt), ".png"))

  p_fdr <- make_plot(sub, "efdr_mean", "efdr_sd", "Empirical FDR", hline = alpha) +
    ggtitle(paste(tt, "- empirical FDR by coverage"))
  save_png(p_fdr, paste0("coverage_fdr_", slug(tt), ".png"))
}
