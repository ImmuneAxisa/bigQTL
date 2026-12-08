paired_qtl_fixture <- function() {
  set.seed(4721)
  n <- 48L
  ids <- paste0("s", seq_len(n))
  genes <- c("a", "b", "c")
  G <- cbind(v1 = rbinom(n, 2, .35), v2 = rbinom(n, 2, .40))
  C <- matrix(rnorm(n), ncol = 1L, dimnames = list(ids, "base"))
  E <- matrix(rnorm(n), ncol = 1L, dimnames = list(ids, "exposure"))
  paired <- cbind(a = rnorm(n), c = rnorm(n))
  rownames(paired) <- ids
  y <- cbind(a = G[, 1L] * E[, 1L] + paired[, "a"] * 2 + rnorm(n),
             b = G[, 1L] / 2 + rnorm(n),
             c = G[, 2L] / 2 + paired[, "c"] * 2 + rnorm(n))
  rownames(y) <- ids
  snps <- list(genotypes = bigstatsr::as_FBM(G), fam = data.frame(sample.ID = ids),
               map = data.frame(marker.ID = colnames(G), chromosome = "1", physical.pos = 10:11))
  coords <- data.frame(pheno_name = genes, chromosome = "1", start = 10L, end = 11L)
  args <- list(bigpheno = bigPheno(y), bigsnp = snps, pheno_coord = coords, design_base = C,
               engine = "torch", cis_window = 0, do_rint = FALSE, min_snps = 1L, output_dir = NULL)
  list(args = args, G = G, y = y, E = E, paired = paired,
       object = bigPheno(paired[rev(ids), c("c", "a"), drop = FALSE]))
}

test_that("paired bigPheno nominal fits align samples and apply only to matched phenotypes", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("libtorch required")
  x <- paired_qtl_fixture()
  args <- x$args
  args$output_dir <- tempfile()
  fit <- do.call(marginalQTL, c(args, list(torch_args = list(paired_covariates = x$object,
                                                            dtype = "float64", block_variants = 1L))))
  rows <- as.data.frame(fit$marginal)
  expect_s3_class(fit$marginal, "Dataset")
  expect_identical(fit$metadata$paired_phenotypes, c("a", "c"))
  expect_equal(fit$metadata$df, c(a = 44, b = 45, c = 44))
  for (i in seq_len(nrow(rows))) {
    gene <- rows$pheno[i]
    X <- cbind(genotype = x$G[, rows$snp[i]], args$design_base)
    if (gene %in% colnames(x$paired)) X <- cbind(X, paired = x$paired[, gene])
    model <- stats::lm(x$y[, gene] ~ X)
    expected <- summary(model)$coefficients[2L, ]
    expect_equal(unname(unlist(rows[i, c("beta", "se", "t_stat", "pvalue")])),
                 unname(expected), tolerance = 1e-10)
  }
})

test_that("paired bigPheno interaction and permutation use the augmented design", {
  skip_if_not_installed("torch")
  skip_if_not_installed("qvalue")
  if (!torch::torch_is_installed()) skip("libtorch required")
  x <- paired_qtl_fixture()
  run <- function(args, mode, opts) do.call(run_conditional_qtl, c(args, list(
    torch_args = c(list(mode = mode, dtype = "float64"), opts)
  )))
  interaction <- list(exposure = x$E, maf_threshold_interaction = 0)
  fit <- run(x$args, "interaction", c(interaction, list(paired_covariates = x$object)))
  expect_equal(fit$metadata$df, c(a = 42, b = 43, c = 42))
  opts <- list(n_perm = 64L, seed = 891L, lambda = 0)
  perm <- run(x$args, "permutation", c(opts, list(paired_covariates = x$object)))
  expect_equal(perm$lead$df, c(44, 45, 44))
  input <- do.call(torchqtl_prepare_input, c(x$args[c("bigpheno", "bigsnp", "pheno_coord")],
                                            list(design = x$args$design_base, cis_window = 0)))
  orders <- torchqtl_orders(nrow(x$G), opts$n_perm, opts$seed)
  for (i in seq_len(ncol(x$y))) {
    gene <- colnames(x$y)[i]
    args <- x$args
    args$pheno_coord <- args$pheno_coord[i, ]
    if (gene %in% colnames(x$paired))
      args$design_base <- cbind(args$design_base, paired = x$paired[, gene])
    reference <- run(args, "interaction", interaction)
    expect_equal(fit$interaction[fit$interaction$pheno == gene, ], reference$interaction,
                 ignore_attr = "row.names", tolerance = 1e-10)
    raw <- torchqtl_perm_scan(input, i, args$design_base, orders, dtype = "float64")
    calibrated <- torchqtl_calibrate(raw$maxima, raw$r, raw$df)
    expect_equal(perm$lead$p_empirical[i], calibrated$p_empirical)
    expect_equal(perm$lead$p_beta[i], calibrated$p_beta, tolerance = 1e-10)
    expect_identical(perm$lead$snp[i], colnames(x$G)[raw$lead])
  }
  expect_error(run(x$args, "independent", list(discovery = perm$discovery)), "incompatible")
})

test_that("paired covariate input diagnoses bad IDs and data", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("libtorch required")
  x <- paired_qtl_fixture()
  fit <- function(object) do.call(marginalQTL, c(x$args, list(
    torch_args = list(paired_covariates = object)
  )))
  expect_error(fit(x$paired), "bigPheno")
  wrong <- x$object
  wrong$colData$pheno_name[1L] <- "other"
  expect_error(fit(wrong), "other")
  wrong <- x$object
  wrong$rowData$sample_name[1L] <- "other"
  expect_error(fit(wrong), "paired covariate samples")
  wrong <- x$object
  wrong$colData$pheno_name[1L] <- wrong$colData$pheno_name[2L]
  expect_error(fit(wrong), "paired covariate phenotype IDs")
  x$object$pheno[1L, 2L] <- NA_real_
  expect_error(fit(x$object), "Nonfinite paired covariate for phenotype a")
})

test_that("a paired lead dosage cannot be selected as its own conditional hit", {
  skip_if_not_installed("torch")
  skip_if_not_installed("qvalue")
  if (!torch::torch_is_installed()) skip("libtorch required")
  x <- paired_qtl_fixture()
  lead <- matrix(x$G[, "v1"], ncol = 1L, dimnames = list(rownames(x$paired), "a"))
  paired <- bigPheno(lead)
  run <- function(mode, options = list()) do.call(marginalQTL, c(x$args, list(
    torch_args = c(list(mode = mode, paired_covariates = paired), options)
  )))
  nominal <- run("nominal")
  expect_true(is.na(nominal$marginal$pvalue[nominal$marginal$pheno == "a" & nominal$marginal$snp == "v1"]))
  expect_identical(nominal$lead$snp[nominal$lead$pheno == "a"], "v2")
  perm <- run("permutation", list(n_perm = 64L, seed = 891L, lambda = 0))
  expect_identical(perm$lead$snp[perm$lead$pheno == "a"], "v2")
  int <- run("interaction", list(exposure = x$E, maf_threshold_interaction = 0))
  aliased <- int$interaction[int$interaction$pheno == "a" & int$interaction$snp == "v1", ]
  expect_identical(unique(aliased$fit_status), 1L)
  expect_true(all(is.na(aliased$pvalue)))
  expect_identical(int$lead$snp[int$lead$pheno == "a"], "v2")
})

test_that("independent mapping retains a paired baseline in every conditional model", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("libtorch required")
  x <- paired_qtl_fixture()
  y <- x$y
  y[, "a"] <- 3 * x$G[, "v1"] + 2 * x$G[, "v2"] + 3 * x$paired[, "a"] + sin(seq_len(nrow(y)))
  x$args$bigpheno <- bigPheno(y)
  settings <- list(mode = "independent", dtype = "float64", n_perm = 64L, seed = 891L,
                   selection_p = "nominal", block_variants = 1L)
  thresholds <- data.frame(pheno_name = c("b", "a"), threshold = 0.01)
  run <- function(args, opts) do.call(run_conditional_qtl, c(args, list(
    torch_args = c(settings, opts)
  )))
  fit <- run(x$args, list(gene_thresholds = thresholds, paired_covariates = x$object))
  expect_identical(fit$metadata$paired_phenotypes, "a")
  expect_equal(fit$lead$df, c(45, 44))
  expect_setequal(fit$independent$snp[fit$independent$pheno == "a"], c("v1", "v2"))
  expect_equal(sum(fit$trace$pheno == "a" & fit$trace$analysis == "allbutone"), 2L)
  for (gene in thresholds$pheno_name) {
    args <- x$args
    args$pheno_coord <- args$pheno_coord[args$pheno_coord$pheno_name == gene, ]
    if (gene %in% colnames(x$paired))
      args$design_base <- cbind(args$design_base, baseline = x$paired[, gene])
    reference <- run(args, list(gene_thresholds = thresholds[thresholds$pheno_name == gene, ]))
    for (stage in c("lead", "trace", "independent", "marginal", "stepwise", "allbutone")) {
      rows <- fit[[stage]]
      expect_equal(rows[rows$pheno == gene, ], reference[[stage]], ignore_attr = "row.names")
    }
  }
})

test_that("independent mapping can reuse paired discovery only with the same model inputs", {
  skip_if_not_installed("torch")
  skip_if_not_installed("qvalue")
  if (!torch::torch_is_installed()) skip("libtorch required")
  x <- paired_qtl_fixture()
  args <- x$args
  opts <- list(paired_covariates = x$object, dtype = "float64", n_perm = 64L,
               seed = 891L, lambda = 0, fdr = 1)
  run <- function(options) do.call(run_conditional_qtl, c(args, list(torch_args = options)))
  args$output_dir <- tempfile()
  discovery <- run(c(opts, list(mode = "permutation", return_nominal = FALSE)))
  saved <- readRDS(file.path(args$output_dir, "torch", "discovery.rds"))
  args["output_dir"] <- list(NULL)
  fresh <- run(c(opts, list(mode = "independent", subset = "a")))
  reused <- run(c(opts, list(mode = "independent", subset = "a", discovery = saved)))
  expect_true(reused$metadata$reused_discovery)
  expect_true(reused$metadata$replayed_marginal)
  expect_gt(nrow(reused$independent), 0L)
  for (stage in c("lead", "trace", "independent", "marginal", "stepwise", "allbutone")) {
    expect_identical(reused[[stage]], fresh[[stage]])
  }
  expect_identical(reused$lead, discovery$lead)
  opts$paired_covariates$pheno[1L, 2L] <- opts$paired_covariates$pheno[1L, 2L] + 0.1
  expect_error(run(c(opts, list(discovery = saved))), "Saved discovery is incompatible")
  opts$paired_covariates <- bigPheno(x$paired + 0.1)
  expect_error(run(c(opts, list(discovery = saved))), "Saved discovery is incompatible")
})

test_that("shared and paired covariates give the same unestimable fit codes", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("libtorch required")
  x <- paired_qtl_fixture()
  args <- x$args
  ids <- rownames(x$paired)
  g <- x$G[, "v1"]
  y <- x$y
  y[, "a"] <- g
  args$bigpheno <- bigPheno(y)
  args$pheno_coord <- args$pheno_coord[1:2, ]
  adjusted <- matrix(g, ncol = 1L, dimnames = list(ids, "dose"))
  values <- matrix(rep(g, 2L), ncol = 2L, dimnames = list(ids, c("a", "b")))
  paired <- bigPheno(values)
  run <- function(design, opts) {
    args["design_base"] <- list(design)
    do.call(marginalQTL, c(args, list(torch_args = opts)))
  }
  shared <- run(cbind(x$args$design_base, adjusted), list())
  pair <- run(x$args$design_base, list(paired_covariates = paired))
  expect_identical(shared$marginal, pair$marginal)
  expect_identical(shared$marginal$fit_status, c(2L, 2L, 1L, 0L))
  expect_true(all(is.na(shared$marginal$pvalue[1:3])))
  expect_identical(shared$lead$snp, c(NA_character_, "v2"))
  expect_identical(shared$lead$n_tested, c(0L, 1L))
})

test_that("an exact LD proxy does not enter the forward model", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("libtorch required")
  x <- paired_qtl_fixture()
  args <- x$args
  g <- x$G[, "v1"]
  G <- cbind(v1 = g, v2 = g)
  args$bigsnp$genotypes <- bigstatsr::as_FBM(G)
  y <- x$y
  y[, "a"] <- g * 5 + sin(seq_along(g))
  args$bigpheno <- bigPheno(y)
  opts <- list(mode = "independent", selection_p = "nominal", n_perm = 64L,
               gene_thresholds = data.frame(pheno_name = "a", threshold = 0.01))
  fit <- do.call(run_conditional_qtl, c(args, list(torch_args = opts)))
  expect_equal(nrow(fit$independent), 1L)
  expect_setequal(fit$stepwise$fit_status, c(1L, 4L))
  expect_true(all(is.na(fit$stepwise$pvalue)))
  expect_equal(tail(fit$trace$n_tested, 1L), 0L)
})
