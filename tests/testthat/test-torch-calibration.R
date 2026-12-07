test_that("permutation calibration reproduces the pinned upstream fit", {
  directory <- test_path("fixtures", "tensorqtl-v1.0.10")
  expected <- read.delim(file.path(directory, "permutation_summary.tsv"))
  maxima <- read.delim(file.path(directory, "permutation_maxima.tsv"))
  for (i in seq_len(nrow(expected))) {
    values <- maxima$r2_max[maxima$phenotype_id == expected$phenotype_id[i]]
    fit <- torchqtl_calibrate(values, expected$cor[i], expected$df[i])
    expect_identical(fit$fit_status, "ok")
    expect_equal(fit$p_empirical, expected$p_empirical[i], tolerance = 1e-14)
    expect_equal(fit$exceedances, expected$exceedances[i])
    expect_equal(fit$effective_df, expected$effective_df[i], tolerance = 1e-6)
    expect_equal(fit$shape1, expected$shape1[i], tolerance = 1e-4)
    expect_equal(fit$shape2, expected$shape2[i], tolerance = 1e-4)
    expect_equal(log(fit$p_effective), log(expected$p_effective[i]), tolerance = 1e-5)
    # The R and SciPy optimizers terminate differently. Compare small tails on
    # the log scale so ordinary absolute-p tolerances cannot hide a bad fit.
    expect_lt(abs(log(fit$p_beta) - log(expected$p_beta[i])), 1e-3)
  }
})

test_that("empirical p-values count equal maxima and retain the permutation floor", {
  maxima <- c(.1, .25, .25, .5, .75)
  fit <- torchqtl_calibrate(maxima, .5, 40)
  reversed <- torchqtl_calibrate(maxima, -.5, 40)
  expect_equal(fit$exceedances, 4)
  expect_equal(fit$p_empirical, 5 / 6)
  expect_equal(reversed, fit)
  perfect <- torchqtl_calibrate(maxima, 1, 40)
  expect_equal(perfect$exceedances, 0)
  expect_equal(perfect$p_empirical, 1 / 6)
  expect_identical(perfect$fit_status, "ok")
  expect_equal(perfect$p_beta, 0)
})

test_that("degenerate nulls expose failed beta fits while keeping empirical counts", {
  for (values in list(rep(.2, 8), rep(0, 8), c(.1, .2, 1), c(0, .1, .2))) {
    fit <- torchqtl_calibrate(values, .5, 40)
    expect_identical(fit$fit_status, "degenerate_null")
    expect_true(is.na(fit$p_beta))
    expect_true(is.na(fit$shape1))
    expect_true(is.na(fit$effective_df))
    expect_equal(fit$p_empirical, (1 + sum(values >= .25)) / (length(values) + 1))
  }
  expect_error(torchqtl_calibrate(NA_real_, .2, 40), "at least two finite")
  expect_error(torchqtl_calibrate(c(.1, Inf), .2, 40), "at least two finite")
  expect_error(torchqtl_calibrate(c(.1, -.1), .2, 40), "squared correlations")
  expect_error(torchqtl_calibrate(c(.1, .2), NA_real_, 40), "one finite correlation")
  expect_error(torchqtl_calibrate(c(.1, .2), 1.1, 40), "one finite correlation")
  expect_error(torchqtl_calibrate(c(.1, .2), .2, 0), "positive finite")
})

test_that("discovery matches the qvalue oracle and keeps phenotype alignment", {
  skip_if_not_installed("qvalue")
  directory <- test_path("fixtures", "tensorqtl-v1.0.10")
  expected <- read.delim(file.path(directory, "qvalues.tsv"))
  summary <- read.delim(file.path(directory, "qvalue_summary.tsv"))
  p <- setNames(expected$p_beta, expected$phenotype_id)
  fit <- torchqtl_discovery(p, summary$fdr)
  expect_equal(unname(fit$qvalue), expected$qvalue, tolerance = 1e-10)
  expect_identical(names(fit$qvalue), expected$phenotype_id)
  expect_equal(fit$pi0, summary$pi0, tolerance = 1e-10)
  expect_equal(fit$cutoff, summary$cutoff)
  expect_identical(unname(fit$passing), expected$passes)
  order <- rev(seq_along(p))
  shuffled <- torchqtl_discovery(p[order], summary$fdr)
  expect_equal(shuffled$qvalue[names(p)], fit$qvalue)
  expect_equal(shuffled$cutoff, fit$cutoff)
  none <- torchqtl_discovery(p, 0)
  expect_false(any(none$passing))
  expect_true(is.na(none$cutoff))
})

test_that("discovery accepts explicit qvalue settings and diagnoses small families", {
  skip_if_not_installed("qvalue")
  fit <- torchqtl_discovery(c(a = .001, b = .2, c = .5), lambda = 0)
  expect_equal(fit$pi0, 1)
  expect_equal(unname(fit$qvalue), c(.003, .3, .5))
  expect_equal(fit$cutoff, .001)
  expect_error(torchqtl_discovery(.001), "discovery q-value estimation failed for 1 phenotypes")
})

test_that("discovery rejects an incomplete family and defines empty results", {
  expect_error(torchqtl_discovery(c(.1, NA_real_)), "finite vector")
  expect_error(torchqtl_discovery(c(.1, -1)), "finite vector")
  expect_error(torchqtl_discovery(matrix(.1)), "finite vector")
  expect_error(torchqtl_discovery(.1, fdr = 1.1), "fdr must")
  expect_error(torchqtl_discovery(.1, lambda = 1), "lambda must")
  expect_identical(torchqtl_discovery(numeric()),
                   list(qvalue = numeric(), cutoff = NA_real_, pi0 = NA_real_, passing = logical()))
})

test_that("the caller can preserve float32 observed squares for exact permutation ties", {
  # This float32 square rounds downward relative to the promoted double.
  correlation <- 0.18000000715255737
  square32 <- 0.03240000084042549
  values <- c(square32, .04, .05, .09, .12)
  preserved <- torchqtl_calibrate(values, correlation, 40, observed_r2 = square32)
  promoted <- torchqtl_calibrate(values, correlation, 40)
  expect_equal(preserved$exceedances, 5)
  expect_equal(preserved$p_empirical, 1)
  expect_equal(promoted$exceedances, 4)
  expect_equal(promoted$p_empirical, 5 / 6)
  expect_equal(preserved$p_effective, torchqtl_correlation_p(square32, preserved$effective_df))
  expect_error(torchqtl_calibrate(values, correlation, 40, observed_r2 = NA_real_), "observed_r2")
  expect_error(torchqtl_calibrate(values, correlation, 40, observed_r2 = 1.01), "observed_r2")
})

test_that("effective-df calibration falls back to upstream moment minimization", {
  directory <- test_path("fixtures", "tensorqtl-v1.0.10")
  expected <- read.delim(file.path(directory, "permutation_summary.tsv"))[1L, ]
  maxima <- read.delim(file.path(directory, "permutation_maxima.tsv"))
  values <- maxima$r2_max[maxima$phenotype_id == expected$phenotype_id]
  # Exercise a root-solver failure independently of optimizer/platform behavior.
  local_mocked_bindings(uniroot = function(...) stop("injected root failure"), .package = "stats")
  fit <- torchqtl_calibrate(values, expected$cor, expected$df)
  expect_identical(fit$fit_status, "ok")
  expect_equal(fit$effective_df, expected$effective_df, tolerance = 1e-6)
  expect_lt(abs(log(fit$p_beta) - log(expected$p_beta)), 1e-3)
})
