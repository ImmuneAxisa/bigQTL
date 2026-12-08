require_torch_permutations <- function() {
  skip_if_not_installed("torch")
  skip_if_not_installed("bigstatsr")
  if (!torch::torch_is_installed()) skip("libtorch is required for permutation tests")
}

make_torch_permutation_input <- function(G, Y, C = NULL) {
  n <- ncol(G)
  ids <- paste0("s", seq_len(n))
  if (is.null(rownames(G))) rownames(G) <- paste0("v", seq_len(nrow(G)))
  if (is.null(rownames(Y))) rownames(Y) <- paste0("y", seq_len(nrow(Y)))
  if (!is.null(C)) rownames(C) <- ids
  torchqtl_prepare_input(
    list(pheno = bigstatsr::as_FBM(t(Y)), rowData = data.frame(sample_name = ids),
         colData = data.frame(pheno_name = rownames(Y))),
    list(genotypes = bigstatsr::as_FBM(t(G)), fam = data.frame(sample.ID = ids),
         map = data.frame(marker.ID = rownames(G), physical.pos = seq_len(nrow(G)), chromosome = "1")),
    data.frame(pheno_name = rownames(Y), chromosome = "1", start = 1, end = nrow(G)), C, cis_window = 0
  )
}

test_that("permutation orders replay without depending on batching or caller RNG", {
  set.seed(87)
  before <- .Random.seed
  orders <- torchqtl_orders(13L, 7L, seed = 19L)
  all <- orders$get(1:7)
  expect_identical(.Random.seed, before)
  expect_identical(all, cbind(orders$get(1:3), orders$get(4:7)))
  expect_identical(all[, 7:1], orders$get(7:1))
  expect_true(all(apply(all, 2L, function(index) identical(sort(index), 1:13))))
  fixed <- torchqtl_orders(13L, seed = 1L, fixed_permutations = all)
  expect_identical(fixed$get(3L), all[, 3L, drop = FALSE])
  expect_error(torchqtl_orders(13L, 7L, fixed_permutations = matrix(1L, 13L, 7L)), "one permutation")
  expect_error(orders$get(8L), "between 1 and n_perm")
  expect_error(orders$get(1.5), "between 1 and n_perm")
})

test_that("bounded permutation maxima reproduce pinned tensorQTL fixtures", {
  require_torch_permutations()
  directory <- test_path("fixtures", "tensorqtl-v1.0.10")
  read_matrix <- function(name) {
    values <- read.delim(file.path(directory, name), check.names = FALSE)
    result <- as.matrix(values[, -1L, drop = FALSE])
    rownames(result) <- values[[1L]]
    result
  }
  G <- read_matrix("genotype.tsv")
  Y <- read_matrix("phenotype.tsv")
  C <- read_matrix("covariates.tsv")
  fixed <- read_matrix("fixed_permutations.tsv")
  input <- make_torch_permutation_input(G, Y, C)
  orders <- torchqtl_orders(ncol(G), ncol(fixed), fixed_permutations = fixed)
  expected <- read.delim(file.path(directory, "permutation_maxima.tsv"))
  summary <- read.delim(file.path(directory, "permutation_summary.tsv"))
  for (i in seq_len(nrow(Y))) {
    actual <- torchqtl_perm_scan(input, i, orders = orders, block_variants = 3L, perm_batch = 37L)
    alternate <- torchqtl_perm_scan(input, i, orders = orders, block_variants = 8L, perm_batch = 256L)
    expect_identical(actual$status, "ok")
    expect_identical(input$variant_ids[actual$lead], summary$variant_id[i])
    expect_equal(actual$r, summary$cor[i], tolerance = 2e-6)
    expect_equal(actual$maxima, expected$r2_max[expected$phenotype_id == rownames(Y)[i]], tolerance = 2e-6)
    expect_equal(actual$maxima, alternate$maxima, tolerance = 2e-6)
    empirical <- (1 + sum(actual$maxima >= actual$r^2)) / (1 + orders$n_perm)
    expect_equal(empirical, summary$p_empirical[i])
    expect_equal(actual$n_tested, 7L)
  }
})

test_that("permutation scans shuffle the original phenotype before current-model projection", {
  require_torch_permutations()
  set.seed(91)
  G <- matrix(runif(5 * 24, 0, 2), 5, 24)
  C <- matrix(rnorm(24), ncol = 1L)
  Y <- matrix(3 * C[, 1L] + G[1L, ] + rnorm(24), 1L)
  input <- make_torch_permutation_input(G, Y, C)
  orders <- torchqtl_orders(24, 9L, 18L)
  actual <- torchqtl_perm_scan(input, 1L, orders = orders, dtype = "float64",
                              block_variants = 1L, perm_batch = 1L)
  g_res <- t(resid(lm(t(G) ~ C)))
  expected <- vapply(seq_len(orders$n_perm), function(j) {
    shuffled <- as.numeric(Y)[orders$get(j)]
    y_res <- resid(lm(shuffled ~ C))
    max(as.numeric(cor(t(g_res), y_res))^2)
  }, numeric(1L))
  expect_equal(actual$maxima, expected, tolerance = 1e-12)
  wrong <- vapply(seq_len(orders$n_perm), function(j) {
    y_res <- resid(lm(as.numeric(Y) ~ C))[orders$get(j)]
    max(as.numeric(cor(t(g_res), y_res))^2)
  }, numeric(1L))
  expect_gt(max(abs(actual$maxima - wrong)), 0.01)
})

test_that("conditioned genotypes are omitted while observed tiles emit once", {
  require_torch_permutations()
  set.seed(62)
  G <- matrix(runif(4 * 30, 0, 2), 4, 30)
  Y <- matrix(2 * G[1L, ] + G[2L, ] + rnorm(30, sd = 0.3), 1L)
  input <- make_torch_permutation_input(G, Y)
  orders <- torchqtl_orders(30, 11L, 81L)
  emitted <- list()
  actual <- torchqtl_perm_scan(input, 1L, C = matrix(G[1L, ], ncol = 1L), orders = orders,
                              excluded = 1L, dtype = "float64", block_variants = 2L,
                              emit = function(batch) emitted[[length(emitted) + 1L]] <<- batch)
  rows <- do.call(rbind, emitted)
  expect_equal(nrow(rows), 4L)
  expect_false(anyDuplicated(rows$snp) > 0L)
  expect_true(all(is.na(rows[1L, c("beta", "se", "t_stat", "pvalue")])))
  expect_identical(actual$lead, 2L)
  expect_equal(actual$n_tested, 3L)
  g_res <- t(resid(lm(t(G[-1L, , drop = FALSE]) ~ G[1L, ])))
  expected <- vapply(seq_len(orders$n_perm), function(j) {
    shuffled <- as.numeric(Y)[orders$get(j)]
    y_res <- resid(lm(shuffled ~ G[1L, ]))
    max(as.numeric(cor(t(g_res), y_res))^2)
  }, numeric(1L))
  expect_equal(actual$maxima, expected, tolerance = 1e-12)
})

test_that("late invalid null columns invalidate the entire variant contribution", {
  require_torch_permutations()
  C <- matrix(c(-1, -1, 1, 1), ncol = 1L)
  Y <- matrix(c(-1, 1, -1, 1), 1L)
  G <- matrix(c(0, 0, 2, 1), 1L)
  input <- make_torch_permutation_input(G, Y, C)
  fixed <- cbind(1:4, c(1L, 3L, 2L, 4L))
  orders <- torchqtl_orders(4L, 2L, fixed_permutations = fixed)
  actual <- torchqtl_perm_scan(input, 1L, orders = orders, perm_batch = 1L, dtype = "float64")
  expect_identical(actual$status, "no_valid_null")
  expect_true(all(is.na(actual$maxima)))
  expect_equal(actual$n_tested, 1L)
})

test_that("small budgets bound both tile axes and invalid inputs diagnose clearly", {
  require_torch_permutations()
  G <- rbind(c(0, 1, 2, 1, 0, 2), c(1, 0, 0, 2, 1, 2))
  Y <- matrix(c(2, 1, 3, 0, 2, 1), 1L)
  input <- make_torch_permutation_input(G, Y)
  orders <- torchqtl_orders(6L, 7L, 1L)
  tiny <- torchqtl_perm_scan(input, 1L, orders = orders, block_bytes = 192 * 6 + 16)
  full <- torchqtl_perm_scan(input, 1L, orders = orders)
  expect_equal(tiny$maxima, full$maxima, tolerance = 1e-6)
  expect_identical(tiny$lead, full$lead)
  expect_error(torchqtl_perm_scan(input, 1L, orders = orders, block_bytes = 100), "one variant")
  expect_error(torchqtl_perm_scan(input, 1L, orders = torchqtl_orders(7, 7, 1)), "sample count")
})

test_that("a shared-design alias does not contribute to permutation maxima", {
  require_torch_permutations()
  set.seed(637)
  n <- 48L
  G <- rbind(alias = rbinom(n, 2L, 0.35), estimable = rbinom(n, 2L, 0.35))
  C <- matrix(G[1L, ], ncol = 1L)
  Y <- matrix(G[1L, ] + G[2L, ] + rnorm(n), nrow = 1L)
  input <- make_torch_permutation_input(G, Y, C)
  reference <- make_torch_permutation_input(G[2L, , drop = FALSE], Y, C)
  orders <- torchqtl_orders(n, 32L)
  observed <- NULL
  actual <- torchqtl_perm_scan(input, 1L, orders = orders, emit = function(rows) observed <<- rows)
  expected <- torchqtl_perm_scan(reference, 1L, orders = orders)
  expect_identical(observed$fit_status, c(1L, 0L))
  expect_equal(actual$n_tested, 1L)
  expect_equal(actual$maxima, expected$maxima, tolerance = 1e-6)
})
