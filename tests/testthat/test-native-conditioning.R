make_joint_fixture <- function() {
  set.seed(891)
  n <- 180L
  ids <- paste0("s", seq_len(n))
  g <- matrix(sample(0:2, n * 9L, replace = TRUE), nrow = n)
  g[, 2L] <- ifelse(runif(n) < 0.6, g[, 1L], g[, 2L])
  covariate <- 0.65 * g[, 1L] + rnorm(n)
  y <- 3 * g[, 1L] - 1.4 * g[, 2L] + 0.7 * g[, 3L] +
    2 * covariate + rnorm(n, sd = 0.16)
  list(
    bigsnp = list(
      genotypes = bigstatsr::as_FBM(g),
      fam = data.frame(sample.ID = ids),
      map = data.frame(chromosome = "1", marker.ID = paste0("rs", seq_len(ncol(g))),
                       physical.pos = 100L + seq_len(ncol(g)))
    ),
    bigpheno = bigPheno(matrix(y, ncol = 1L, dimnames = list(ids, "trait"))),
    pheno_coord = data.frame(pheno_name = "trait", chromosome = "1", start = 101L, end = 109L),
    design = data.frame(covariate = covariate, row.names = ids),
    g = g,
    y = y
  )
}

run_joint_fixture <- function(d, ...) {
  fastqtl_cis(
    d$bigpheno, d$bigsnp, d$pheno_coord, d$design,
    cis_window = 0, do_conditioning = TRUE, do_allbutone = TRUE,
    pval_threshold = 1e-8, ...
  )
}

expect_joint_lm <- function(d, rows, conditioned) {
  expect_equal(nrow(rows), ncol(d$g))
  expect_setequal(rows$snp, d$bigsnp$map$marker.ID)
  for (j in seq_len(nrow(rows))) {
    snp <- match(rows$snp[j], d$bigsnp$map$marker.ID)
    if (snp %in% conditioned) {
      expect_true(all(is.na(rows[j, c("beta", "se", "t_stat", "pvalue")])))
    } else {
      model <- data.frame(y = d$y, tested = d$g[, snp], covariate = d$design$covariate)
      if (length(conditioned)) {
        model[paste0("lead", conditioned)] <- as.data.frame(d$g[, conditioned, drop = FALSE])
      }
      fit <- lm(y ~ ., data = model)
      expected <- summary(fit)$coefficients[2L, ]
      actual <- unlist(rows[j, c("beta", "se", "t_stat", "pvalue")], use.names = FALSE)
      expect_equal(actual[1:3], unname(expected[1:3]), tolerance = 1e-9)
      expect_equal(log(actual[4L]), unname(log(expected[4L])), tolerance = 1e-9)
    }
  }
}

test_that("native stepwise and all-but-one scans fit the joint model", {
  d <- make_joint_fixture()
  d$design$redundant <- 2 * d$design$covariate
  out <- run_joint_fixture(d)
  leads <- out$lead[out$lead$analysis == "stepwise", ]
  expect_equal(leads$snp, c("rs1", "rs2", "rs3"))
  expect_equal(leads$step, 0:2)
  for (table in out[c("nominal", "allbutone", "lead")]) {
    expect_false("round" %in% names(table))
    expect_equal(sum(names(table) == "step"), 1L)
  }
  expect_equal(unique(out$allbutone$step), 2L)
  expect_true(all(out$nominal$analysis == "stepwise"))
  expect_true(all(out$allbutone$analysis == "allbutone"))
  expect_false("fdr" %in% names(out$nominal))
  expect_false("fdr" %in% names(out$allbutone))
  expect_setequal(unique(out$allbutone$indep), 1:3)
  for (i in seq_along(leads$snp)) {
    stepwise <- out$nominal[out$nominal$step == i - 1L, ]
    stepwise_conditioned <- seq_len(i - 1L)
    if (i > 1L) {
      expect_equal(unique(stepwise$conditioning_snps),
                   paste0("rs", stepwise_conditioned, collapse = ";"))
    }
    expect_joint_lm(d, stepwise, stepwise_conditioned)

    abo <- out$allbutone[out$allbutone$indep == i, ]
    abo_conditioned <- setdiff(1:3, i)
    expect_equal(unique(abo$conditioning_snps),
                 paste0("rs", abo_conditioned, collapse = ";"))
    expect_joint_lm(d, abo, abo_conditioned)
  }
})

test_that("native stepwise retains step zero and emits only passing conditional steps", {
  d <- make_joint_fixture()
  expect_warning(capped <- run_joint_fixture(d, max_steps = 1L), "max_steps")
  expect_setequal(capped$nominal$step, 0:1)
  expect_setequal(capped$allbutone$indep, 1:2)
  expect_equal(capped$lead$snp[capped$lead$analysis == "stepwise"], c("rs1", "rs2"))

  never <- fastqtl_cis(
    d$bigpheno, d$bigsnp, d$pheno_coord, d$design, cis_window = 0,
    do_conditioning = TRUE, do_allbutone = TRUE, pval_threshold = 1e-250
  )
  expect_equal(unique(never$nominal$step), 0L)
  expect_equal(never$lead$snp, "rs1")
  expect_equal(nrow(never$nominal), ncol(d$g))
  expect_equal(NROW(never$allbutone), 0L)
})

test_that("conditional lead ties follow original SNP order", {
  d <- make_joint_fixture()
  d$bigsnp$genotypes[, 9L] <- d$g[, 1L]
  d$bigsnp$map$physical.pos[c(1L, 9L)] <- d$bigsnp$map$physical.pos[c(9L, 1L)]
  out <- run_joint_fixture(d)
  expect_equal(out$lead$snp[out$lead$analysis == "stepwise"], c("rs1", "rs2", "rs3"))
  aliases <- out$nominal[out$nominal$step > 0L & out$nominal$snp == "rs9", ]
  expect_true(all(is.na(aliases$pvalue)))
})

test_that("conditional permutation fields reflect actual permutations by stage", {
  d <- make_joint_fixture()
  run <- function(...) {
    run_joint_fixture(d, mode = "permutation", n_perm = 64L, seed = 41L, ...)
  }
  nominal <- run()
  initial <- nominal$lead$analysis == "stepwise" & nominal$lead$step == 0L
  expect_true(all(nominal$lead$n_perm[initial] == 64L))
  expect_true(all(nominal$lead$n_perm[!initial] == 0L))
  expect_true(all(is.na(nominal$lead$p_emp2[!initial])))
  expect_true(all(is.na(nominal$nominal$p_perm[nominal$nominal$step > 0L])))
  expect_true(all(is.na(nominal$allbutone$p_perm)))

  perm <- run(permute_conditioning = TRUE)
  expect_equal(perm$lead$snp, nominal$lead$snp)
  expect_true(all(perm$lead$n_perm == 64L))
  expect_true(all(is.finite(perm$lead$p_emp2)))
  bounded <- run(permute_conditioning = TRUE, threads = 2L, output_rows = 2L,
                 batch_size = 1L)
  expect_identical(bounded$nominal, perm$nominal)
  expect_identical(bounded$allbutone, perm$allbutone)
  expect_identical(bounded$lead, perm$lead)
})

test_that("native wrapper estimates agree with the legacy engine", {
  d <- make_joint_fixture()
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  run <- function(engine) {
    run_conditional_qtl(
      d$bigpheno, d$bigsnp, d$pheno_coord, d$design, cis_window = 0,
      do_rint = FALSE, min_snps = 1L, pval_threshold = 1e-8,
      output_dir = file.path(path, engine), engine = engine
    )
  }
  native <- run("fastqtl")
  legacy <- run("legacy")
  expect_named(native, c("stepwise", "allbutone", "stepwise_dir", "allbutone_dir"))
  for (stage in c("stepwise", "allbutone")) {
    actual <- as.data.frame(native[[stage]])
    expect_false("round" %in% names(actual))
    expect_equal(sum(names(actual) == "step"), 1L)
    expected <- as.data.frame(legacy[[stage]])
    group <- if (stage == "stepwise") "step" else "indep"
    key <- function(rows) paste(rows[[group]], rows$snp)
    expect_setequal(key(actual), key(expected))
    expected <- expected[match(key(actual), key(expected)), ]
    well_defined <- is.finite(actual$pvalue)
    expect_true(all(is.finite(expected$pvalue[well_defined])))
    for (column in c("beta", "se", "t_stat")) {
      expect_equal(actual[[column]][well_defined], expected[[column]][well_defined],
                   tolerance = 1e-9)
    }
    expect_equal(log(actual$pvalue[well_defined]), log(expected$pvalue[well_defined]),
                 tolerance = 1e-9)
  }
})

test_that("public wrapper defaults restore preprocessing and use the native engine", {
  expect_equal(formals(bigQTL)$n_pheno_pcs, 5)
  expect_equal(formals(bigQTL)$n_geno_pcs, 5)
  expect_true(formals(run_conditional_qtl)$do_rint)
  expect_true(formals(marginalQTL)$do_rint)
  expect_false(formals(fastqtl_cis)$do_rint)

  d <- make_joint_fixture()
  out <- run_conditional_qtl(d$bigpheno, d$bigsnp, d$pheno_coord, d$design,
                             cis_window = 0, output_dir = NULL, min_snps = 1L)
  expect_named(out, c("stepwise", "allbutone", "stepwise_dir", "allbutone_dir"))
  expect_true(all(out$stepwise$analysis == "stepwise"))
  without_pcs <- bigQTL(d$bigpheno, d$bigsnp, d$pheno_coord, d$design,
                        n_pheno_pcs = 0L, n_geno_pcs = 0L,
                        cis_window = 0, output_dir = NULL, min_snps = 1L)
  expect_equal(without_pcs, out)
  transformed <- rint(d$y)
  step0 <- out$stepwise[out$stepwise$step == 0L & out$stepwise$snp == "rs1", ]
  fit <- lm(transformed ~ d$g[, 1L] + d$design$covariate)
  expect_equal(step0$beta, unname(coef(fit)[2L]), tolerance = 1e-9)
})
