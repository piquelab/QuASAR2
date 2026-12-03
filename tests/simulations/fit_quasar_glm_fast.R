# fit_quasar_glm_fast.R - the same computation as fitQuasar_GLM() from QuASAR2, step by step, but faster.
# Source this AFTER loading QuASAR2 (it uses the package functions adjustedLogLikPhi and fitBetaBinomialGLM).
#   fit_quasar_glm_fast(dd, model, eps = 0.001, prior.df = 10, cores = 1)
# returns list(results, dispersions, eps), like fitQuasar_GLM().
library(parallel)
library(dplyr)
library(tibble)

# The steps of estimateDispersionQuasar() and fitQuasar_GLM() from the package, in the same order
# and with the same package functions (adjustedLogLikPhi, fitBetaBinomialGLM), so the numbers are
# identical.
# Only how each unit's rows are found differs, and the loops over units can run on several cores.
# this has the updated calculation for solving the hessian
fit_quasar_glm_fast <- function(dd, model, eps = 0.001, prior.df = 10, cores = 1) {
  ids <- unique(dd$identifier)
  parts <- split(dd, dd$identifier)[ids]
  over_units <- function(FUN) {
    out <- mclapply(seq_along(ids), FUN, mc.cores = cores)
    bad <- vapply(out, function(o) inherits(o, "try-error"), NA)
    if (any(bad)) stop(attr(out[[which(bad)[1]]], "condition"))
    out
  }
  # 1. dispersions, as in estimateDispersionQuasar()
  cat("Calculating average abundances...\n")
  abundance <- dd %>%
    group_by(identifier) %>%
    summarize(avg_log_cov = log(mean(R + A)))
  avg_log_cov <- abundance$avg_log_cov
  names(avg_log_cov) <- abundance$identifier
  cat("Estimating common dispersion...\n")
  sample_ids <- ids
  common_ll <- function(phi) {
    sum(unlist(over_units(function(k) adjustedLogLikPhi(phi, parts[[k]], model, eps))))
  }
  opt_common <- optimize(common_ll, interval = c(-10, 10), maximum = TRUE)
  phi_common <- opt_common$maximum
  cat("Common phi:", phi_common, "(M =", exp(-phi_common), ")\n")
  cat("Estimating trended dispersion...\n")
  phi_rough <- setNames(unlist(over_units(function(k) {
    target <- function(phi) adjustedLogLikPhi(phi, parts[[k]], model, eps)
    opt <- optimize(target, interval = c(-10, 10), maximum = TRUE)
    return(opt$maximum)
  })), sample_ids)
  trend_fit <- loess(phi_rough ~ avg_log_cov[sample_ids], span = 0.7)
  phi_trend <- predict(trend_fit, newdata = data.frame(avg_log_cov = avg_log_cov))
  phi_trend[is.na(phi_trend)] <- phi_common
  names(phi_trend) <- ids
  cat("Estimating moderated tagwise dispersions...\n")
  phi_tagwise <- setNames(unlist(over_units(function(k) {
    snp_dd <- parts[[k]]
    id <- ids[k]
    target <- function(phi) {
      adjustedLogLikPhi(phi, snp_dd, model, eps) - 0.5 * prior.df * (phi - phi_trend[id])^2
    }
    opt <- optimize(target, interval = c(-10, 10), maximum = TRUE)
    return(opt$maximum)
  })), ids)
  disps <- list(common = phi_common, trend = phi_trend, tagwise = phi_tagwise, prior.df = prior.df)

  # 2. final fits and Wald tests, as in fitQuasar_GLM()
  cat("Fitting final GLMs...\n")
  results_list <- over_units(function(k) {
    id <- ids[k]
    snp_dd <- parts[[k]]
    phi <- disps$tagwise[id]
    fit <- fitBetaBinomialGLM(snp_dd, model, phi, eps)
    X <- model.matrix(model, snp_dd)
    iH <- tryCatch(solve(fit$hessian), error = function(e) MASS::ginv(fit$hessian))
    rownames(iH) <- colnames(iH) <- colnames(fit$hessian)
    se <- sqrt(diag(iH))
    tibble(
      identifier = id,
      term = colnames(X),
      estimate = fit$par,
      std.error = se,
      statistic = estimate / std.error,
      p.value = 2 * pnorm(-abs(statistic)),
      phi = phi,
      M = exp(-phi)
    )
  })
  list(results = bind_rows(results_list), dispersions = disps, eps = eps)
}
