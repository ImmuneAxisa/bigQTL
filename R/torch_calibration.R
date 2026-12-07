# Adapted from tensorQTL v1.0.10 core.py and post.py.
# See inst/COPYRIGHTS and inst/licenses/tensorqtl-BSD-3-Clause.txt.
# These functions operate on host doubles and require no torch runtime.
torchqtl_correlation_p <- function(r2, df) {
  2 * stats::pt(sqrt(df * r2 / (1 - r2)), df = df, lower.tail = FALSE)
}

torchqtl_beta_moments <- function(p) {
  average <- mean(p)
  variance <- mean((p - average)^2)
  shape1 <- average * (average * (1 - average) / variance - 1)
  c(shape1, shape1 * (1 / average - 1))
}

torchqtl_calibrate <- function(maxima, r, df, observed_r2 = r^2) {
  if (!is.numeric(maxima) || !is.null(dim(maxima)) || length(maxima) < 2L ||
      any(!is.finite(maxima) | maxima < 0 | maxima > 1)) {
    stop("maxima must contain at least two finite squared correlations in [0, 1]", call. = FALSE)
  }
  if (!is.numeric(r) || length(r) != 1L || !is.finite(r) || abs(r) > 1) {
    stop("r must be one finite correlation in [-1, 1]", call. = FALSE)
  }
  if (!is.numeric(df) || length(df) != 1L || !is.finite(df) || df <= 0) {
    stop("df must be one positive finite number", call. = FALSE)
  }
  if (!is.numeric(observed_r2) || length(observed_r2) != 1L ||
      !is.finite(observed_r2) || observed_r2 < 0 || observed_r2 > 1) {
    stop("observed_r2 must be one finite squared correlation in [0, 1]", call. = FALSE)
  }
  # The caller may supply the square computed in the original tensor dtype.
  # Squaring a float32 correlation after promotion to an R double can change
  # exact permutation ties and their empirical counts.
  exceedances <- sum(maxima >= observed_r2)
  result <- list(p_beta = NA_real_, p_empirical = (exceedances + 1) / (length(maxima) + 1),
                 effective_df = NA_real_, p_effective = NA_real_, shape1 = NA_real_,
                 shape2 = NA_real_, exceedances = exceedances, fit_status = "degenerate_null")
  # Endpoint null probabilities have an undefined beta log likelihood. Preserve
  # the empirical result and report the failed calibration explicitly.
  if (length(unique(maxima)) < 2L || any(maxima == 0 | maxima == 1)) return(result)
  objective <- function(log_df) {
    p <- torchqtl_correlation_p(maxima, exp(log_df))
    shape <- torchqtl_beta_moments(p)[1L]
    if (!is.finite(shape) || shape <= 0) return(NA_real_)
    log(shape)
  }
  # A log-df parameterization matches the release. Bracket the moment equation
  # around the model df before fitting; invalid objective values cannot become
  # a successful optimizer result.
  log_df <- log(df)
  lower <- upper <- log_df
  lower_value <- upper_value <- objective(log_df)
  root <- NA_real_
  if (is.finite(lower_value)) {
    if (abs(lower_value) < 1e-10) root <- log_df
    for (iteration in seq_len(30L)) {
      if (is.finite(root)) break
      lower <- log_df - iteration * log(2)
      upper <- log_df + iteration * log(2)
      lower_value <- objective(lower)
      upper_value <- objective(upper)
      if (is.finite(lower_value) && is.finite(upper_value) &&
          sign(lower_value) != sign(upper_value)) {
        fitted <- tryCatch(stats::uniroot(objective, c(lower, upper), tol = 1e-9),
                           error = function(e) NULL)
        if (!is.null(fitted)) root <- fitted$root
        break
      }
    }
  }
  result$fit_status <- "df_fit_failed"
  effective_df <- exp(root)
  if (!is.finite(root)) {
    # The release falls back to minimizing |moment shape1(df) - 1| directly
    # over df. Reject nonpositive proposals and verify the moment residual.
    fallback_objective <- function(candidate_df) {
      if (!is.finite(candidate_df) || candidate_df <= 0) return(1e100)
      p <- torchqtl_correlation_p(maxima, candidate_df)
      shape <- torchqtl_beta_moments(p)[1L]
      if (!is.finite(shape) || shape <= 0) return(1e100)
      abs(shape - 1)
    }
    # R warns about one-dimensional Nelder-Mead. This deliberate fallback
    # follows the upstream method and is accepted only after residual checks.
    fallback <- tryCatch(suppressWarnings(stats::optim(
      df, fallback_objective, method = "Nelder-Mead",
      control = list(reltol = 1e-10, maxit = 1000L))), error = function(e) NULL)
    if (is.null(fallback) || fallback$convergence != 0L ||
        !is.finite(fallback$par) || fallback$par <= 0 ||
        fallback_objective(fallback$par) > 1e-4) return(result)
    effective_df <- as.numeric(fallback$par)
  }
  probabilities <- torchqtl_correlation_p(maxima, effective_df)
  if (any(!is.finite(probabilities) | probabilities <= 0 | probabilities >= 1)) return(result)
  initial <- torchqtl_beta_moments(probabilities)
  result$fit_status <- "beta_fit_failed"
  if (any(!is.finite(initial) | initial <= 0)) return(result)
  sum_log_p <- sum(log(probabilities))
  sum_log_one_minus_p <- sum(log1p(-probabilities))
  likelihood <- function(shapes) {
    if (any(!is.finite(shapes) | shapes <= 0)) return(Inf)
    (1 - shapes[1L]) * sum_log_p + (1 - shapes[2L]) * sum_log_one_minus_p +
      length(probabilities) * lbeta(shapes[1L], shapes[2L])
  }
  fit <- tryCatch(stats::optim(initial, likelihood, method = "Nelder-Mead",
                               control = list(reltol = 1e-12, maxit = 2000L)),
                  error = function(e) NULL)
  if (is.null(fit) || fit$convergence != 0L || any(!is.finite(fit$par) | fit$par <= 0)) return(result)
  p_effective <- torchqtl_correlation_p(observed_r2, effective_df)
  p_beta <- stats::pbeta(p_effective, fit$par[1L], fit$par[2L])
  result$fit_status <- "tail_failed"
  if (!is.finite(p_effective) || !is.finite(p_beta)) return(result)
  result$p_beta <- p_beta
  result$effective_df <- effective_df
  result$p_effective <- p_effective
  result$shape1 <- fit$par[1L]
  result$shape2 <- fit$par[2L]
  result$fit_status <- "ok"
  result
}

torchqtl_discovery <- function(p_beta, fdr = 0.05, lambda = NULL) {
  if (!is.numeric(p_beta) || !is.null(dim(p_beta)) ||
      any(!is.finite(p_beta) | p_beta < 0 | p_beta > 1)) {
    stop("p_beta must be a finite vector of discovery probabilities in [0, 1]", call. = FALSE)
  }
  if (!is.numeric(fdr) || length(fdr) != 1L || !is.finite(fdr) || fdr < 0 || fdr > 1) {
    stop("fdr must be one finite number in [0, 1]", call. = FALSE)
  }
  if (!is.null(lambda) && (!is.numeric(lambda) || !length(lambda) ||
      any(!is.finite(lambda) | lambda < 0 | lambda >= 1))) {
    stop("lambda must contain finite values in [0, 1)", call. = FALSE)
  }
  if (!length(p_beta)) {
    return(list(qvalue = numeric(), cutoff = NA_real_, pi0 = NA_real_, passing = logical()))
  }
  if (!requireNamespace("qvalue", quietly = TRUE)) {
    stop("the qvalue package is required for discovery-based independent mapping", call. = FALSE)
  }
  fit <- tryCatch({
    if (is.null(lambda)) qvalue::qvalue(p_beta) else qvalue::qvalue(p_beta, lambda = lambda)
  }, error = function(e) {
    stop("discovery q-value estimation failed for ", length(p_beta),
         " phenotypes: ", conditionMessage(e), call. = FALSE)
  })
  if (length(fit$qvalues) != length(p_beta) || any(!is.finite(fit$qvalues)) ||
      length(fit$pi0) != 1L || !is.finite(fit$pi0)) {
    stop("discovery q-value estimation returned invalid results", call. = FALSE)
  }
  qvalues <- stats::setNames(as.numeric(fit$qvalues), names(p_beta))
  passing <- qvalues <= fdr
  cutoff <- if (any(passing)) max(p_beta[passing]) else NA_real_
  list(qvalue = qvalues, cutoff = cutoff, pi0 = as.numeric(fit$pi0), passing = passing)
}
