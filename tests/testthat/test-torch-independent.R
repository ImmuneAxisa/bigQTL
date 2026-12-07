make_torch_signal_input <- function() {
  list(phenotype_ids = c("g1", "g2", "g3"), variant_ids = c("A", "B", "C", "D"))
}

make_torch_signal_row <- function(gene = "g1", index = 1L, p = 0.01, eligible = TRUE,
                                  cutoff = 0.05, df = 20, status = "ok") {
  data.frame(pheno = gene, snp = c("A", "B", "C", "D")[index],
             variant_index = as.integer(index), pvalue = p / 10,
             p_empirical = p, p_beta = p, qvalue = p, eligible = eligible,
             cutoff = cutoff, df = df, status = status, stringsAsFactors = FALSE)
}

test_that("backward replacement uses the frozen forward set and original rank", {
  input <- make_torch_signal_input()
  discovery <- make_torch_signal_row()
  calls <- list()
  answers <- list(make_torch_signal_row(index = 2L), make_torch_signal_row(p = 0.2),
                  make_torch_signal_row(index = 3L), make_torch_signal_row(index = 2L))
  scan <- function(i, conditioning_indices, analysis, rank) {
    calls[[length(calls) + 1L]] <<- list(i = i, indices = conditioning_indices,
                                      analysis = analysis, rank = rank)
    answers[[length(calls)]]
  }
  result <- torchqtl_independent(input, discovery, scan)
  expect_identical(result$independent$snp, c("C", "B"))
  expect_identical(result$independent$forward_snp, c("A", "B"))
  expect_identical(result$independent$rank, 1:2)
  expect_identical(result$independent$conditioning_snps, c("B", "A"))
  expect_identical(calls[[3L]]$indices, 2L)
  expect_identical(calls[[4L]]$indices, 1L)
  expect_identical(calls[[4L]]$analysis, "allbutone")
  expect_equal(result$trace$decision, c("selected", "selected", "threshold_failed", "selected", "selected"))
})

test_that("backward deduplication retains the first passing occurrence", {
  discovery <- make_torch_signal_row()
  answers <- list(make_torch_signal_row(index = 2L), make_torch_signal_row(p = 0.2),
                  make_torch_signal_row(index = 3L), make_torch_signal_row(index = 3L))
  call <- 0L
  scan <- function(i, conditioning_indices, analysis, rank) {
    call <<- call + 1L
    answers[[call]]
  }
  result <- torchqtl_independent(make_torch_signal_input(), discovery, scan)
  expect_identical(result$independent$snp, "C")
  expect_identical(result$independent$rank, 1L)
  expect_identical(tail(result$trace$decision, 1), "duplicate_winner")
  expect_false(tail(result$trace$passed, 1))
})

test_that("singleton and exhausted or repeated forward fits produce diagnostic traces", {
  discovery <- make_torch_signal_row()
  scan <- function(i, conditioning_indices, analysis, rank) make_torch_signal_row(index = 1L)
  result <- torchqtl_independent(make_torch_signal_input(), discovery, scan)
  expect_identical(result$independent$snp, "A")
  expect_identical(result$independent$analysis, "stepwise")
  expect_identical(result$trace$decision, c("selected", "repeated_winner"))
  scan <- function(i, conditioning_indices, analysis, rank) make_torch_signal_row(df = 0)
  result <- torchqtl_independent(make_torch_signal_input(), discovery, scan)
  expect_identical(result$trace$decision, c("selected", "invalid_df"))
  scan <- function(i, conditioning_indices, analysis, rank) make_torch_signal_row(status = "no_valid_variants")
  result <- torchqtl_independent(make_torch_signal_input(), discovery, scan)
  expect_identical(result$trace$status, c("ok", "no_valid_variants"))
  expect_identical(result$trace$decision, c("selected", "scan_status"))
})

test_that("manual cutoffs gate marginal seeds independently and include equality", {
  input <- make_torch_signal_input()
  discovery <- rbind(make_torch_signal_row("g1", p = 0.02, eligible = FALSE),
                     make_torch_signal_row("g2", p = 0.02, eligible = FALSE))
  thresholds <- data.frame(pheno_name = c("g1", "g2"), threshold = c(0.01, 0.02))
  calls <- integer()
  scan <- function(i, conditioning_indices, analysis, rank) {
    calls <<- c(calls, i)
    make_torch_signal_row(input$phenotype_ids[i], p = 0.5)
  }
  result <- torchqtl_independent(input, discovery, scan, thresholds)
  expect_identical(result$independent$pheno, "g2")
  expect_identical(result$independent$cutoff_source, "manual_gene")
  expect_equal(result$trace$decision, c("threshold_failed", "selected", "threshold_failed"))
  expect_identical(calls, 2L)
  # A preselected gene absent from discovery gets its own marginal scan.
  calls <- integer()
  result <- torchqtl_independent(input, discovery, scan,
                                 data.frame(pheno_name = "g3", threshold = 0.01))
  expect_identical(calls, 3L)
  expect_identical(result$trace$decision, "threshold_failed")
})

test_that("subsets retain discovery eligibility and the original global cutoff", {
  input <- make_torch_signal_input()
  discovery <- rbind(make_torch_signal_row("g1", p = 0.01),
                     make_torch_signal_row("g2", p = 0.04),
                     make_torch_signal_row("g3", p = 0.2, eligible = FALSE))
  scan <- function(i, conditioning_indices, analysis, rank) {
    make_torch_signal_row(input$phenotype_ids[i], p = 0.2)
  }
  full <- torchqtl_independent(input, discovery, scan)
  part <- torchqtl_independent(input, discovery, scan, subset = c("g1", "g3"))
  expect_identical(part$independent$pheno, "g1")
  expect_equal(part$independent$cutoff, 0.05)
  expect_equal(part$trace$cutoff, c(0.05, 0.05))
  expect_equal(part$independent$p_beta, full$independent$p_beta[full$independent$pheno == "g1"])
  # A release beta CDF can underflow to zero for an extremely strong discovery.
  zero <- make_torch_signal_row(p = 0, cutoff = 0)
  result <- torchqtl_independent(input, zero, scan)
  expect_identical(result$independent$snp, "A")
  expect_equal(result$independent$cutoff, 0)
})

test_that("manual scales and invalid configuration are checked", {
  input <- make_torch_signal_input()
  discovery <- make_torch_signal_row(p = 0.02)
  scan <- function(i, conditioning_indices, analysis, rank) make_torch_signal_row(p = 0.9)
  threshold <- data.frame(pheno_name = "g1", threshold = 0.005)
  nominal <- torchqtl_independent(input, discovery, scan, threshold, selection_p = "nominal")
  expect_identical(nominal$independent$snp, "A")
  beta <- torchqtl_independent(input, discovery, scan, threshold)
  expect_equal(nrow(beta$independent), 0L)
  expect_error(torchqtl_independent(input, discovery, scan, selection_p = "nominal"), "provide gene_thresholds")
  expect_error(torchqtl_independent(input, discovery, scan,
                                    rbind(threshold, threshold)), "unique")
  threshold$threshold <- NA_real_
  expect_error(torchqtl_independent(input, discovery, scan, threshold), "finite numbers")
  threshold$threshold <- 0.01
  threshold$pheno_name <- "missing"
  expect_error(torchqtl_independent(input, discovery, scan, threshold), "IDs absent")
  discovery$n_perm <- 32L
  expect_error(torchqtl_independent(input, discovery, scan,
                                    data.frame(pheno_name = "g1", threshold = 0.001),
                                    selection_p = "empirical"), "attainable minimum")
})

test_that("empty discoveries and failed backward fits retain typed empty schemas", {
  input <- make_torch_signal_input()
  discovery <- make_torch_signal_row(eligible = FALSE)
  scan <- function(...) stop("must not scan")
  empty <- torchqtl_independent(input, discovery, scan)
  expect_equal(nrow(empty$independent), 0L)
  expect_type(empty$independent$rank, "integer")
  discovery$eligible <- TRUE
  answers <- list(make_torch_signal_row(index = 2L), make_torch_signal_row(p = 0.2),
                  make_torch_signal_row(index = 3L, p = 0.2), make_torch_signal_row(index = 2L, p = 0.2))
  call <- 0L
  scan <- function(i, conditioning_indices, analysis, rank) {
    call <<- call + 1L
    answers[[call]]
  }
  failed <- torchqtl_independent(input, discovery, scan)
  expect_equal(nrow(failed$independent), 0L)
  expect_equal(sum(failed$trace$analysis == "allbutone"), 2)
})

test_that("controller replays the real upstream forward and replacement decisions", {
  directory <- test_path("fixtures", "tensorqtl-v1.0.10")
  initial <- read.delim(file.path(directory, "independent_input.tsv"), check.names = FALSE)
  oracle <- read.delim(file.path(directory, "independent_trace.tsv"), check.names = FALSE)
  expected <- read.delim(file.path(directory, "independent.tsv"), check.names = FALSE)
  input <- list(phenotype_ids = initial$phenotype_id, variant_ids = paste0("variant_", 1:8))
  discovery <- data.frame(pheno = initial$phenotype_id, snp = initial$variant_id,
                          variant_index = match(initial$variant_id, input$variant_ids),
                          df = 60, status = "ok", eligible = TRUE,
                          cutoff = max(initial$pval_beta), p_beta = initial$pval_beta)
  call <- 0L
  scan <- function(i, conditioning_indices, analysis, rank) {
    call <<- call + 1L
    row <- oracle[call, , drop = FALSE]
    expect_identical(input$phenotype_ids[i], row$phenotype_id)
    expect_identical(paste(input$variant_ids[conditioning_indices], collapse = ";"), row$conditioning_ids)
    data.frame(pheno = row$phenotype_id, snp = row$variant_id,
               variant_index = match(row$variant_id, input$variant_ids),
               df = row$df, status = "ok", p_beta = row$p_beta)
  }
  result <- torchqtl_independent(input, discovery, scan)
  expect_equal(call, nrow(oracle))
  expect_identical(result$independent$pheno, expected$phenotype_id)
  expect_identical(result$independent$snp, expected$variant_id)
  expect_identical(result$independent$rank, expected$rank)
  expect_equal(result$independent$p_beta, expected$pval_beta)
  expect_identical(result$independent$forward_snp, c("variant_3", "variant_1", "variant_5"))
})
