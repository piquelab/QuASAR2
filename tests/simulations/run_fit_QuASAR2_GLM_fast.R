#!/usr/bin/env Rscript
# run_fit_QuASAR2_GLM_fast.R
# Fits the fast version of fitQuasar_GLM (same steps and package functions, identical numbers,
# see fit_quasar_glm_fast.R) on a saved simulated dataset and saves raw results.
# Same interface and output layout as run_fit_QuASAR2_GLM.R; method label "QuASAR_GLM_fast".
#
# Usage:
#   Rscript run_fit_QuASAR2_GLM_fast.R <rds_path> <out_dir>
# Cores: SLURM_CPUS_PER_TASK if set, otherwise 1 (1 = same cores as the package run, a fair timing).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2)
  stop("Usage: Rscript run_fit_QuASAR2_GLM_fast.R <rds_path> <out_dir>")

rds_path <- args[1]
out_dir  <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

devtools::load_all("/rs/rs_grp_scaipgenetic/QuASAR2")
source("/rs/rs_grp_scaipgenetic/QuASAR2/R/quasar_glm.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
})

# the fast function lives next to this script
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "fit_quasar_glm_fast.R"))

# ---- load data ---------------------------------------------------------------
obj        <- readRDS(rds_path)
dd         <- obj$dd
truth      <- obj$truth        # pre-computed in 01_generate_data.R
sim_params <- obj$sim_params
stem       <- tools::file_path_sans_ext(basename(rds_path))

# ---- fit ---------------------------------------------------------------------
message(sprintf("Fitting fast fitQuasar_GLM on %d core(s) ...", cores))
t0          <- proc.time()
res_glm     <- fit_quasar_glm_fast(dd, ~ Treatment, cores = cores)
elapsed_sec <- (proc.time() - t0)[["elapsed"]]
message(sprintf("fast fitQuasar_GLM finished in %.1f seconds", elapsed_sec))

# ---- tidy results for each coefficient ---------------------------------------
tidy_coef <- function(term_str, test_label, truth_col) {
  res_glm$results %>%
    filter(term == term_str) %>%
    mutate(padj = p.adjust(p.value, "BH")) %>%
    left_join(
      truth %>% select(identifier, is_ASE, is_cASE),
      by = "identifier"
    ) %>%
    transmute(
      method    = "QuASAR_GLM_fast",
      test      = test_label,
      truth_col = truth_col,
      identifier,
      pvalue    = as.numeric(p.value),
      padj      = as.numeric(padj),
      truth_pos = as.logical(.data[[truth_col]])
    )
}

res <- bind_rows(
  tidy_coef("Treatmenttreatment", "cASE (trt coef)", "is_cASE"),
  tidy_coef("(Intercept)",        "ASE (intercept)", "is_ASE")
)

# ---- M estimates (per-SNP from results slot) ---------------------------------
m_est <- res_glm$results %>%
  distinct(identifier, M) %>%
  transmute(
    method         = "QuASAR_GLM_fast",
    identifier,
    M_est          = M,
    estimate_level = "SNP"
  ) %>%
  left_join(truth %>% select(identifier, mean_RA), by = "identifier") %>%
  mutate(M_true = sim_params$M)

# ---- save as named list ------------------------------------------------------
out_file <- file.path(out_dir, paste0(stem, "_GLMfast.rds"))
saveRDS(
  list(
    results     = res,
    M_estimates = m_est,
    sim_params  = sim_params,
    elapsed_sec = elapsed_sec,
    cores       = cores
  ),
  out_file
)
message("Saved: ", out_file)
