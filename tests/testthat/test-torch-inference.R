test_that("public manual conditioning reproduces the upstream backward replacement", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("CPU libtorch required")
  directory <- test_path("fixtures", "tensorqtl-v1.0.10")
  read <- function(name) read.delim(file.path(directory, paste0(name, ".tsv")), check.names = FALSE)
  matrix_input <- function(name) {
    tab <- read(name)
    vals <- as.matrix(tab[-1])
    rownames(vals) <- tab[[1L]]
    vals
  }
  g <- matrix_input("independent_genotype")
  y <- matrix_input("independent_phenotype")
  C <- matrix_input("covariates")
  ids <- colnames(g)
  snps <- list(genotypes = bigstatsr::as_FBM(t(g)), fam = data.frame(sample.ID = ids),
               map = data.frame(marker.ID = rownames(g), chromosome = "1",
                                physical.pos = seq(100, by = 10, length.out = nrow(g))))
  coords <- data.frame(pheno_name = rownames(y), chromosome = "1", start = 130, end = 130)
  threshold <- max(read("independent_input")$pval_beta) * 1.01
  opts <- list(gene_thresholds = data.frame(pheno_name = rownames(y), threshold = threshold),
               fixed_permutations = matrix_input("fixed_permutations"), perm_batch = 64)
  args <- list(bigpheno = bigPheno(t(y)), bigsnp = snps, pheno_coord = coords, design_base = C,
               engine = "torch", do_rint = FALSE, min_snps = 1L, output_dir = tempfile())
  run <- function(options) do.call(run_conditional_qtl, c(args, list(torch_args = options)))
  fit <- run(opts)
  expected <- read("independent")
  expect_equal(fit$independent$snp, expected$variant_id)
  expect_equal(fit$independent$rank, expected$rank)
  expect_true(any(fit$independent$snp != fit$independent$forward_snp))
  expect_s3_class(fit$allbutone, "Dataset")
  expect_gt(nrow(as.data.frame(fit$stepwise)), 0L)
  for (stage in c("marginal", "stepwise", "allbutone")) {
    path <- fit[[paste0(stage, "_dir")]]
    expect_identical(basename(path), stage)
    expect_true(length(list.files(path, recursive = TRUE, pattern = "[.]parquet$")) > 0L)
    rows <- as.data.frame(fit[[stage]])
    expect_identical(unique(rows$analysis), stage)
    expect_true(all(if (stage == "marginal") rows$step == 0L else rows$step > 0L))
  }
  expect_true(all(as.data.frame(fit$allbutone)$indep > 0L))
  expect_identical(arrow::read_parquet(file.path(args$output_dir, "torch", "trace.parquet"))$analysis,
                   fit$trace$analysis)
  expect_equal(arrow::read_parquet(file.path(args$output_dir, "torch", "independent.parquet"),
                                   as_data_frame = TRUE)$snp, expected$variant_id)
  opts$gene_thresholds <- NULL
  opts$lambda <- 0
  skip_if_not_installed("qvalue")
  args$output_dir <- tempfile()
  discovery <- run(c(opts, list(mode = "permutation", return_nominal = FALSE)))
  expect_null(discovery$marginal)
  expect_null(discovery$marginal_dir)
  expect_false(dir.exists(file.path(args$output_dir, "torch", "marginal")))
  opts$discovery <- readRDS(file.path(args$output_dir, "torch", "discovery.rds"))
  args["output_dir"] <- list(NULL)
  opts$subset <- "gene_1"
  subset <- run(c(opts, list(return_nominal = FALSE)))
  expect_identical(subset$lead$cutoff, discovery$lead$cutoff)
  expect_true(all(subset$independent$pheno == "gene_1"))
  args$output_dir <- tempfile()
  summary <- run(c(opts, list(return_nominal = FALSE)))
  for (stage in c("marginal", "stepwise", "allbutone")) {
    expect_null(summary[[stage]])
    expect_null(summary[[paste0(stage, "_dir")]])
    expect_false(dir.exists(file.path(args$output_dir, "torch", stage)))
  }
  expect_setequal(list.files(file.path(args$output_dir, "torch")),
                  c("discovery.rds", "lead.parquet", "independent.parquet", "trace.parquet"))
  expect_false(summary$metadata$replayed_marginal)
  args["output_dir"] <- list(NULL)
  fresh_opts <- opts
  fresh_opts$discovery <- NULL
  fresh <- run(fresh_opts)
  args$output_dir <- tempfile()
  observed_only <- logical()
  original <- torchqtl_perm_scan
  testthat::local_mocked_bindings(torchqtl_perm_scan = function(..., compute_null = TRUE) {
    observed_only <<- c(observed_only, !compute_null)
    original(..., compute_null = compute_null)
  })
  replay <- run(opts)
  expect_true(replay$metadata$reused_discovery)
  expect_true(replay$metadata$replayed_marginal)
  expect_equal(sum(observed_only), nrow(coords))
  expect_identical(replay$lead, fresh$lead)
  expect_identical(replay$independent, fresh$independent)
  for (stage in c("marginal", "stepwise", "allbutone")) {
    disk <- as.data.frame(as.data.frame(replay[[stage]]))
    memory <- fresh[[stage]]
    order_rows <- function(x) order(x$pheno, x$step, x$indep, x$snp)
    expect_equal(disk[order_rows(disk), names(memory)], memory[order_rows(memory), ],
                 ignore_attr = "row.names")
  }
  args$output_dir <- tempfile()
  args$min_snps <- 999L
  empty <- run(fresh_opts)
  for (stage in c("marginal", "stepwise", "allbutone")) {
    expect_s3_class(empty[[stage]], "Dataset")
    expect_identical(as.data.frame(as.data.frame(empty[[stage]])), torchqtl_marginal_template())
  }
  args$min_snps <- 1L
  args["output_dir"] <- list(NULL)
  for (fbm in list(args$bigsnp$genotypes, args$bigpheno$pheno)) {
    value <- fbm[1L, 1L]
    replacement <- if (value == 0) 1 else 0
    # Touching a file preserves the model. Use a fixed timestamp for both
    # content edits so a metadata-only signature would miss them.
    timestamp <- as.POSIXct("2024-01-01", tz = "UTC")
    expect_true(Sys.setFileTime(fbm$backingfile, timestamp))
    expect_true(run(c(opts, list(return_nominal = FALSE)))$metadata$reused_discovery)
    fbm[1L, 1L] <- replacement
    expect_true(Sys.setFileTime(fbm$backingfile, timestamp))
    expect_error(run(opts), "Saved discovery is incompatible")
    fbm[1L, 1L] <- value
    expect_true(run(c(opts, list(return_nominal = FALSE)))$metadata$reused_discovery)
  }
  args$design_base[1, 1] <- 10
  expect_error(run(opts), "incompatible")
})
