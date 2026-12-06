require_torch_core <- function() {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("libtorch is required for CPU kernel tests")
}

make_torch_core_fixture <- function() {
  set.seed(720)
  n <- 41L
  C <- cbind(age = rnorm(n), exposure = rnorm(n))
  G <- matrix(runif(4L * n, 0, 2), 4L, n,
              dimnames = list(paste0("v", 1:4), paste0("s", seq_len(n))))
  Y <- rbind(y1 = 0.6 * G[1L, ] + 0.4 * C[, 1L] + rnorm(n),
             y2 = -0.8 * G[2L, ] - C[, 2L] + rnorm(n))
  list(G = G, Y = Y, C = C)
}

test_that("CPU double additive kernel matches joint lm coefficients", {
  require_torch_core()
  x <- make_torch_core_fixture()
  actual <- torchqtl_nominal(x$G, x$Y, x$C, dtype = "float64")
  expect_identical(dim(actual$cor), c(4L, 2L))
  expect_identical(dimnames(actual$cor), list(rownames(x$G), rownames(x$Y)))
  expect_equal(actual$df, ncol(x$G) - 2L - ncol(x$C))
  for (i in seq_len(nrow(x$G))) {
    for (j in seq_len(nrow(x$Y))) {
      fit <- lm(x$Y[j, ] ~ x$G[i, ] + x$C)
      expected <- unname(summary(fit)$coefficients[2L, ])
      expect_equal(actual$beta[i, j], expected[1L], tolerance = 1e-10)
      expect_equal(actual$se[i, j], expected[2L], tolerance = 1e-10)
      expect_equal(actual$t_stat[i, j], expected[3L], tolerance = 1e-10)
      expect_equal(actual$pvalue[i, j], expected[4L], tolerance = 1e-10)
    }
  }
})

test_that("float32 kernel retains signs, singleton axes and tile invariance", {
  require_torch_core()
  x <- make_torch_core_fixture()
  all <- torchqtl_nominal(x$G, x$Y, x$C)
  one <- torchqtl_nominal(x$G[1L, , drop = FALSE], x$Y[1L, , drop = FALSE], x$C)
  reversed <- torchqtl_nominal(2 - x$G, x$Y, x$C)
  expect_identical(dim(one$cor), c(1L, 1L))
  expect_equal(unname(one$cor[1L, 1L]), unname(all$cor[1L, 1L]), tolerance = 2e-6)
  expect_equal(reversed$beta, -all$beta, tolerance = 3e-6)
  expect_equal(reversed$pvalue, all$pvalue, tolerance = 3e-6)
  expect_true(all(all$valid_genotype))
  expect_true(all(all$valid_phenotype))
})

test_that("no-covariate and zero-correlation fits have finite standard errors", {
  require_torch_core()
  g <- matrix(c(-1, -1, 1, 1), 1L)
  y <- matrix(c(-1, 1, -1, 1), 1L)
  out <- torchqtl_nominal(g, y, dtype = "float64")
  expect_equal(out$beta[1L, 1L], 0)
  expect_equal(out$se[1L, 1L], 1 / sqrt(2))
  expect_equal(out$t_stat[1L, 1L], 0)
  expect_equal(out$pvalue[1L, 1L], 1)
  exact <- torchqtl_nominal(g, g, dtype = "float64")
  expect_equal(exact$beta[1L, 1L], 1)
  expect_equal(exact$se[1L, 1L], 0)
  expect_equal(exact$t_stat[1L, 1L], Inf)
  expect_equal(exact$pvalue[1L, 1L], 0)
})

test_that("constant rows stay in place with unavailable model statistics", {
  require_torch_core()
  x <- make_torch_core_fixture()
  G <- rbind(constant = rep(1, ncol(x$G)), x$G[1L, , drop = FALSE])
  Y <- rbind(constant = rep(2, ncol(x$Y)), x$Y[1L, , drop = FALSE])
  out <- torchqtl_nominal(G, Y, x$C)
  expect_identical(unname(out$valid_genotype), c(FALSE, TRUE))
  expect_identical(unname(out$valid_phenotype), c(FALSE, TRUE))
  for (name in c("cor", "beta", "se", "t_stat", "pvalue")) {
    expect_true(all(is.na(out[[name]][1L, ])))
    expect_true(all(is.na(out[[name]][, 1L])))
    expect_true(is.finite(out[[name]][2L, 2L]))
  }
})

test_that("invalid designs fail before a regression can be reported", {
  require_torch_core()
  x <- make_torch_core_fixture()
  expect_error(torchqtl_nominal(x$G, x$Y, cbind(1, x$C)), "full column rank")
  expect_error(torchqtl_nominal(x$G, x$Y, cbind(x$C, x$C[, 1L])), "full column rank")
  expect_error(torchqtl_nominal(x$G, x$Y[, -1L, drop = FALSE]), "same sample")
  expect_error(torchqtl_nominal(x$G, x$Y, x$C[-1L, , drop = FALSE]), "samples-by-covariates")
  expect_error(torchqtl_nominal(x$G[, 1:3, drop = FALSE], x$Y[, 1:3, drop = FALSE],
                              x$C[1:3, , drop = FALSE]), "degrees of freedom")
  x$G[1L, 1L] <- NA_real_
  expect_error(torchqtl_nominal(x$G, x$Y), "finite numeric matrix")
})

test_that("covariate scales and a nearly collinear full-rank design preserve double fits", {
  require_torch_core()
  x <- make_torch_core_fixture()
  C <- cbind(x$C[, 1L], x$C[, 1L] + 1e-5 * x$C[, 2L])
  actual <- torchqtl_nominal(x$G, x$Y, C, dtype = "float64")
  scaled <- torchqtl_nominal(x$G, x$Y, sweep(C, 2L, c(1e-4, 1e4), "*"), dtype = "float64")
  expect_equal(actual$beta, scaled$beta, tolerance = 1e-9)
  fit <- lm(x$Y[1L, ] ~ x$G[1L, ] + C)
  expected <- unname(summary(fit)$coefficients[2L, ])
  expect_equal(actual$beta[1L, 1L], expected[1L], tolerance = 1e-9)
  expect_equal(actual$se[1L, 1L], expected[2L], tolerance = 1e-9)
})

read_torch_oracle_matrix <- function(path) {
  table <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  result <- as.matrix(table[, -1L, drop = FALSE])
  storage.mode(result) <- "double"
  rownames(result) <- table[[1L]]
  result
}

test_that("CPU float32 kernel agrees with pinned tensorQTL nominal fixture", {
  require_torch_core()
  directory <- test_path("fixtures", "tensorqtl-v1.0.10")
  G <- read_torch_oracle_matrix(file.path(directory, "imputed_genotype.tsv"))
  Y <- read_torch_oracle_matrix(file.path(directory, "phenotype.tsv"))
  C <- read_torch_oracle_matrix(file.path(directory, "covariates.tsv"))
  expected <- read.delim(file.path(directory, "nominal.tsv"), check.names = FALSE)
  actual <- torchqtl_nominal(G, Y, C)
  indices <- cbind(match(expected$variant_id, rownames(G)),
                   match(expected$phenotype_id, rownames(Y)))
  for (name in c("cor", "beta", "se", "t_stat", "pvalue")) {
    expect_equal(unname(actual[[name]][indices]), expected[[name]], tolerance = 1e-5)
  }
  expect_equal(actual$genotype_var[indices[, 1L]], expected$genotype_var, tolerance = 1e-5)
  expect_equal(actual$phenotype_var[indices[, 2L]], expected$phenotype_var, tolerance = 1e-5)
  expect_equal(rep(actual$df, nrow(expected)), expected$df)
})


test_that("a prepared covariate projection can be reused across variant tiles", {
  require_torch_core()
  x <- make_torch_core_fixture()
  projection <- torchqtl_residualizer(x$C, ncol(x$G))
  complete <- torchqtl_nominal(x$G, x$Y, x$C)
  tile <- torchqtl_nominal(x$G[1:2, , drop = FALSE], x$Y, residualizer = projection)
  expect_equal(tile$beta, complete$beta[1:2, , drop = FALSE], tolerance = 2e-6)
  expect_error(torchqtl_nominal(x$G, x$Y, x$C, residualizer = projection), "not both")
  expect_error(torchqtl_nominal(x$G, x$Y, dtype = "float64", residualizer = projection),
               "match sample count")
})


test_that("CPU double and no-covariate paths reproduce their upstream fixtures", {
  require_torch_core()
  directory <- test_path("fixtures", "tensorqtl-v1.0.10")
  G <- read_torch_oracle_matrix(file.path(directory, "imputed_genotype.tsv"))
  Y <- read_torch_oracle_matrix(file.path(directory, "phenotype.tsv"))
  C <- read_torch_oracle_matrix(file.path(directory, "covariates.tsv"))
  cases <- list(
    list(file = "nominal_double.tsv", C = C, dtype = "float64", tolerance = 1e-10),
    list(file = "nominal_no_covariates.tsv", C = NULL, dtype = "float32", tolerance = 1e-5)
  )
  for (case in cases) {
    expected <- read.delim(file.path(directory, case$file), check.names = FALSE)
    actual <- torchqtl_nominal(G, Y, case$C, dtype = case$dtype)
    indices <- cbind(match(expected$variant_id, rownames(G)),
                     match(expected$phenotype_id, rownames(Y)))
    for (name in c("cor", "beta", "se", "t_stat", "pvalue")) {
      # tensorQTL casts SE to float32 even in its double diagnostic path.
      tolerance <- case$tolerance
      if (case$dtype == "float64" && name == "se") tolerance <- 1e-7
      expect_equal(unname(actual[[name]][indices]), expected[[name]], tolerance = tolerance)
    }
  }
})

test_that("aligned FBM tiles feed the CPU kernel without changing regression fits", {
  require_torch_core()
  skip_if_not_installed("bigstatsr")
  x <- make_torch_core_fixture()
  n <- ncol(x$G)
  ids <- colnames(x$G)
  geno_order <- rev(seq_len(n))
  pheno_order <- c(seq.int(2L, n), 1L)
  raw <- t(x$G)
  raw[3L, 2L] <- NA_real_
  bigsnp <- list(genotypes = bigstatsr::as_FBM(raw[geno_order, ]),
                 fam = data.frame(sample.ID = ids[geno_order]),
                 map = data.frame(marker.ID = rownames(x$G), chromosome = "1",
                                  physical.pos = c(110, 90, 100, 105)))
  bigpheno <- list(pheno = bigstatsr::as_FBM(t(x$Y)[pheno_order, ]),
                   rowData = data.frame(sample_name = ids[pheno_order]),
                   colData = data.frame(pheno_name = rownames(x$Y)))
  design <- x$C
  rownames(design) <- ids
  coordinates <- data.frame(pheno_name = "y1", chromosome = "1", start = 100, end = 100)
  input <- torchqtl_prepare_input(bigpheno, bigsnp, coordinates, design, cis_window = 10)
  projection <- torchqtl_residualizer(input$C, length(input$sample_ids), dtype = "float64")
  offset <- 1L
  collected <- list()
  repeat {
    tile <- torchqtl_read_tile(input, 1L, offset = offset, block_variants = 1L)
    actual <- torchqtl_nominal(tile$G, tile$Y, dtype = "float64", residualizer = projection)
    j <- tile$variant_indices
    dosage <- raw[, j]
    dosage[is.na(dosage)] <- mean(dosage, na.rm = TRUE)
    expected <- unname(summary(lm(x$Y[1L, ] ~ dosage + x$C))$coefficients[2L, ])
    expect_equal(unname(actual$beta[1L, 1L]), expected[1L], tolerance = 1e-10)
    expect_equal(unname(actual$se[1L, 1L]), expected[2L], tolerance = 1e-10)
    expect_equal(unname(actual$pvalue[1L, 1L]), expected[4L], tolerance = 1e-10)
    collected[[length(collected) + 1L]] <- actual$beta
    if (tile$done) break
    offset <- tile$next_offset
  }
  combined <- do.call(rbind, collected)
  complete <- torchqtl_read_tile(input, 1L, block_variants = 4L)
  all <- torchqtl_nominal(complete$G, complete$Y, complete$C, dtype = "float64")
  expect_equal(combined, all$beta, tolerance = 1e-10)
  expect_identical(rownames(combined), rownames(x$G))
})
