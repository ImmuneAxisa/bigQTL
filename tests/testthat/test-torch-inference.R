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
  expect_gt(nrow(as.data.frame(fit$stepwise)), nrow(g))
  expect_equal(arrow::read_parquet(file.path(args$output_dir, "torch", "independent.parquet"),
                                   as_data_frame = TRUE)$snp, expected$variant_id)
  opts$gene_thresholds <- NULL
  opts$lambda <- 0
  args["output_dir"] <- list(NULL)
  discovery <- run(c(opts, list(mode = "permutation", return_nominal = FALSE)))
  opts$discovery <- discovery$discovery
  opts$subset <- "gene_1"
  subset <- run(c(opts, list(return_nominal = FALSE)))
  expect_identical(subset$lead$cutoff, discovery$lead$cutoff)
  expect_true(all(subset$independent$pheno == "gene_1"))
  args$design_base[1, 1] <- 10
  expect_error(run(opts), "incompatible")
})
