interaction_fixture <- function() {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("libtorch is required")
  set.seed(193)
  n <- 41L
  ids <- paste0("s", seq_len(n))
  exposure <- cbind(binary = rep(0:1, length.out = n), continuous = rnorm(n))
  rownames(exposure) <- ids
  C <- matrix(rnorm(n), ncol = 1L, dimnames = list(ids, "age"))
  G <- cbind(v1 = runif(n, 0, 2), v2 = runif(n, 0, 2))
  Y <- cbind(gene = G[, 2L] * exposure[, 2L] * 4 + rnorm(n, sd = 0.1))
  list(G = G, Y = Y, E = exposure, C = C, ids = ids)
}

interaction_scan <- function(x, E = x$E, path = NULL, limit = 3L, maf = 0.05, device = "cpu", dtype = "float64") {
  ids <- x$ids
  markers <- colnames(x$G)
  phenos <- colnames(x$Y)
  run_conditional_qtl(
    bigsnp = list(genotypes = bigstatsr::as_FBM(x$G), fam = data.frame(sample.ID = ids),
                  map = data.frame(marker.ID = markers, chromosome = "1", physical.pos = seq_along(markers))),
    bigpheno = list(pheno = bigstatsr::as_FBM(x$Y), rowData = data.frame(sample_name = ids),
                    colData = data.frame(pheno_name = phenos)),
    pheno_coord = data.frame(pheno_name = phenos, chromosome = "1", start = 1, end = 1),
    design_base = x$C, engine = "torch", output_dir = path,
    torch_args = list(mode = "interaction", exposure = E, dtype = dtype, device = device, block_variants = limit,
                      maf_threshold_interaction = maf))
}

test_that("single and multiple exposure joint models match lm for every term", {
  x <- interaction_fixture()
  Y <- cbind(x$Y, other = x$G[, 1L] + sin(x$C[, 1L]))
  for (cols in list(1L, 2L, 1:2)) {
    E <- x$E[, cols, drop = FALSE]
    fit <- torchqtl_interaction_nominal(t(x$G), t(Y), E, x$C, dtype = "float64")
    for (i in seq_len(ncol(x$G))) for (j in seq_len(ncol(Y))) {
      g <- x$G[, i]
      model <- stats::lm(Y[, j] ~ x$C + g + E + g:E)
      tab <- unname(summary(model)$coefficients[-c(1, 2), , drop = FALSE])
      expect_equal(fit$df, model$df.residual)
      for (k in seq_along(c("beta", "se", "t_stat", "pvalue"))) {
        field <- c("beta", "se", "t_stat", "pvalue")[k]
        expect_equal(unname(fit[[field]][i, , j]), tab[, k], tolerance = 1e-8)
      }
    }
  }
})

test_that("interaction tiles preserve sample alignment, lead and typed parquet rows", {
  x <- interaction_fixture()
  reverse <- x$E[rev(x$ids), , drop = FALSE]
  one <- interaction_scan(x, reverse, limit = 1L)
  path <- tempfile()
  disk <- interaction_scan(x, path = path, limit = 2L)
  expect_equal(one$lead, disk$lead)
  expect_identical(one$lead$snp, "v2")
  expect_identical(one$lead$exposure, "continuous")
  expect_equal(one$lead$n_tested, 2)
  restored <- as.data.frame(dplyr::collect(disk$interaction))
  expect_equal(one$interaction, restored[names(one$interaction)])
  expect_equal(as.data.frame(arrow::read_parquet(file.path(path, "torch", "lead.parquet"))), one$lead)
  expect_true(all(c("qr:cpu", "pvalue:cpu") %in% one$metadata$host_operations))
  expect_error(interaction_scan(x, path = path), "not empty")
  expect_true(file.exists(file.path(path, "torch", "lead.parquet")))
})

test_that("single exposure MAF uses stable equal-sized halves even with ties", {
  x <- interaction_fixture()
  # Odd n, 21 zero exposures: the last zero belongs to the upper half.
  lower <- order(x$E[, 1], method = "radix")[seq_len(nrow(x$E) %/% 2L)]
  x$G <- cbind(x$G, upper_only = x$G[, 1], constant = 1, missing = NA_real_)
  x$G[lower, "upper_only"] <- 0
  boundary <- x$G[, "upper_only"]
  boundary[lower[1L]] <- 2  # lower MAF is exactly 0.05
  x$G <- cbind(x$G, boundary = boundary)
  single <- interaction_scan(x, x$E[, 1, drop = FALSE])
  expect_identical(unique(single$interaction$snp), c("v1", "v2", "boundary"))
  multi <- interaction_scan(x)
  expect_identical(unique(multi$interaction$snp), c("v1", "v2", "upper_only", "boundary"))
  x$G <- x$G[, c("constant", "missing"), drop = FALSE]
  empty <- interaction_scan(x)
  expect_identical(empty$lead$status, "no_valid_variants")
  expect_equal(nrow(empty$interaction), 0L)
})

test_that("interaction scan identifies singular designs and handles constant outcomes", {
  x <- interaction_fixture()
  bad <- cbind(x$E, age = x$C[, 1])
  expect_error(interaction_scan(x, bad), "full-rank")
  G <- rbind(singular_snp = rep(1, nrow(x$E)))
  aliased <- torchqtl_interaction_nominal(G, t(x$Y), x$E, dtype = "float64")
  expect_equal(as.integer(aliased$fit_status), 1L)
  expect_true(all(is.na(aliased$pvalue)))
  x$Y[,] <- 1
  flat <- interaction_scan(x)
  expect_identical(flat$lead$status, "no_valid_variants")
  expect_true(all(is.na(flat$interaction$pvalue)))
})

test_that("interaction OOM replays the tile before rows or leads are committed", {
  x <- interaction_fixture()
  reference <- interaction_scan(x, limit = 1L)
  original <- torchqtl_interaction_tile
  testthat::local_mocked_bindings(torchqtl_interaction_tile = function(input, i, offset, limit, ...) {
    if (limit > 1L) stop("CUDA out of memory")
    original(input, i, offset, limit, ...)
  })
  retry <- interaction_scan(x, limit = 3L)
  expect_equal(retry$interaction, reference$interaction)
  expect_equal(retry$lead, reference$lead)
  expect_equal(retry$metadata$memory_retries, 1L)
})

test_that("a concurrent publisher keeps its output and failed staging is cleaned", {
  x <- interaction_fixture()
  path <- tempfile()
  marker <- file.path(path, "torch", "published.txt")
  original <- torchqtl_interaction_tile
  testthat::local_mocked_bindings(torchqtl_interaction_tile = function(...) {
    if (!file.exists(marker)) {
      dir.create(dirname(marker))
      writeLines("completed by concurrent scan", marker)
    }
    original(...)
  })
  expect_error(suppressWarnings(interaction_scan(x, path = path)), "Cannot publish")
  expect_equal(readLines(marker), "completed by concurrent scan")
  expect_equal(list.files(path, all.files = TRUE, no.. = TRUE), "torch")
})


for (backend in c("cuda", "mps")) {
  test_that(paste("public interaction agrees with CPU on", backend), {
    x <- interaction_fixture()
    if (backend == "cuda" && !torch::cuda_is_available()) skip("CUDA unavailable")
    if (backend == "mps" && (!"backends_mps_is_available" %in% getNamespaceExports("torch") ||
        !torch::backends_mps_is_available())) skip("Apple MPS unavailable")
    expected <- interaction_scan(x, dtype = "float32")
    fit <- interaction_scan(x, device = backend, dtype = "float32")
    expect_identical(fit$metadata$device, torchqtl_device(backend))
    expect_identical(fit$lead$snp, expected$lead$snp)
    expect_identical(fit$lead$exposure, expected$lead$exposure)
    for (field in c("beta", "se", "t_stat"))
      expect_equal(fit$interaction[[field]], expected$interaction[[field]], tolerance = 2e-5)
  })
}

test_that("interaction rank checks retain aliased and dependent products in Parquet", {
  x <- interaction_fixture()
  g <- x$G[, "v1"]
  for (dtype in c("float32", "float64")) {
    for (adjustment in list(x$E[, 1L], x$E[, 1L] - x$E[, 2L])) {
      case <- x
      # In the second design both residual product columns have variation,
      # but their difference lies in the shared design.
      case$C <- cbind(x$C, known_product = g * adjustment)
      result <- interaction_scan(case, path = tempfile(), limit = 2L, dtype = dtype)
      terms <- as.data.frame(result$interaction)
      expect_identical(unique(terms$fit_status[terms$snp == "v1"]), 3L)
      expect_identical(unique(terms$fit_status[terms$snp == "v2"]), 0L)
      expect_true(all(is.na(terms$pvalue[terms$snp == "v1"])))
      expect_identical(result$lead$snp, "v2")
      expect_equal(result$lead$n_tested, 1)
    }
  }
})
