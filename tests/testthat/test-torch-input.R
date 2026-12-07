make_torch_input_fixture <- function(coded = FALSE) {
  ids <- paste0("s", 1:6)
  dosage <- cbind(
    c(0, 0.5, 1, 1.5, 2, 0.4), c(2, 1.6, 1.5, 1, 0.5, 0),
    c(NA, 0, 1, 2, NA, 1), rep(NA_real_, 6), rep(0, 6), c(2, 0, 2, 0, 2, 0)
  )
  geno_order <- c(3L, 1L, 5L, 2L, 6L, 4L)
  pheno_order <- c(6L, 5L, 1L, 2L, 4L, 3L)
  g <- dosage[geno_order, ]
  if (coded) {
    code <- rep(NA_real_, 256L)
    values <- sort(unique(as.vector(g[!is.na(g)])))
    codes <- 10L + seq_along(values) * 7L
    code[codes + 1L] <- values
    bytes <- matrix(as.raw(255), nrow(g), ncol(g))
    bytes[!is.na(g)] <- as.raw(codes[match(g[!is.na(g)], values)])
    fbm <- bigstatsr::FBM.code256(nrow(g), ncol(g), code = code)
    fbm[,] <- bytes
  } else fbm <- bigstatsr::as_FBM(g)
  expression <- cbind(a = c(1, 4, 2, 7, 3, 8), b = 6:1)
  list(
    bigsnp = list(genotypes = fbm, fam = data.frame(sample.ID = ids[geno_order]),
                  map = data.frame(marker.ID = paste0("rs", 1:6),
                                   chromosome = c(rep("1", 5), "2"),
                                   physical.pos = c(102, 98, 100, 101, 99, 100))),
    bigpheno = list(pheno = bigstatsr::as_FBM(expression[pheno_order, ]),
                    rowData = data.frame(sample_name = ids[pheno_order]),
                    colData = data.frame(pheno_name = c("a", "b"))),
    pheno_coord = data.frame(pheno_name = c("a", "b"), chromosome = c("1", "3"),
                            start = c(100, 100), end = c(100, 100)),
    design = matrix(c(3, 1, 6, 2, 5), ncol = 1,
                    dimnames = list(ids[c(3, 1, 6, 2, 5)], "covariate")),
    dosage = dosage, expression = expression
  )
}

prepare_torch_input_fixture <- function(d, ...) {
  torchqtl_prepare_input(d$bigpheno, d$bigsnp, d$pheno_coord, d$design, ...)
}

test_that("torch input aligns FBMs and preserves input order inside inclusive windows", {
  d <- make_torch_input_fixture()
  input <- prepare_torch_input_fixture(d, cis_window = 2)
  expect_identical(input$sample_ids, rownames(d$design))
  expect_identical(torchqtl_window_indices(input, 1), 1:5)
  expect_equal(input$C, d$design)
  first <- torchqtl_read_tile(input, 1, block_variants = 2)
  rows <- match(input$sample_ids, paste0("s", 1:6))
  expected <- t(d$dosage[rows, 1:2])
  dimnames(expected) <- list(c("rs1", "rs2"), input$sample_ids)
  expect_equal(first$G, expected)
  expect_equal(unname(first$Y), matrix(d$expression[rows, 1], nrow = 1))
  expect_identical(first$variant_indices, 1:2)
  expect_false(first$done)
  expect_equal(first$next_offset, 3L)
  exact <- prepare_torch_input_fixture(d, cis_window = 0)
  expect_identical(torchqtl_window_indices(exact, 1), 3L)
  empty <- torchqtl_read_tile(input, 2)
  expect_identical(dim(empty$G), c(0L, 5L))
  expect_identical(dim(empty$Y), c(1L, 5L))
  expect_true(empty$done)
})

test_that("torch tiles decode code256 and impute on aligned samples without rounding", {
  d <- make_torch_input_fixture()
  normal <- prepare_torch_input_fixture(d, cis_window = 2)
  coded <- prepare_torch_input_fixture(make_torch_input_fixture(TRUE), cis_window = 2)
  actual <- torchqtl_read_tile(normal, 1, block_variants = 10)
  decoded <- torchqtl_read_tile(coded, 1, block_variants = 10)
  expect_equal(decoded, actual)
  # Aligned observed values of rs3 are 1, 1 and 0, so its mean is 2/3.
  expect_equal(unname(actual$G["rs3", ]), c(1, 2/3, 1, 0, 2/3))
  expect_identical(actual$imputation_precision, "float64")
  expect_equal(unname(actual$missing_mask["rs3", ]), c(FALSE, TRUE, FALSE, FALSE, TRUE))
  reconstructed <- actual$G
  reconstructed[actual$missing_mask] <- NA_real_
  rows <- match(normal$sample_ids, paste0("s", 1:6))
  expect_equal(unname(reconstructed), t(d$dosage[rows, actual$variant_indices, drop = FALSE]))
  expect_identical(actual$excluded$snp, "rs4")
  expect_identical(actual$excluded$reason, "all_missing")
  expect_identical(actual$variant_indices, c(1L, 2L, 3L, 5L))
  limited <- torchqtl_read_tile(normal, 1, block_variants = 10, block_bytes = 64 * 5)
  expect_identical(dim(limited$G), c(1L, 5L))
  expect_error(torchqtl_read_tile(normal, 1, block_bytes = 64 * 5 - 1), "cannot hold")
  filtered <- torchqtl_read_tile(normal, 1, block_variants = 10, maf_threshold = 0.1)
  expect_false(5L %in% filtered$variant_indices)
  expect_equal(filtered$excluded$reason[filtered$excluded$snp == "rs5"], "maf")
  skipped <- torchqtl_read_tile(normal, 1, offset = 4, block_variants = 1)
  expect_identical(dim(skipped$G), c(0L, 5L))
  expect_identical(skipped$next_offset, 5L)
  expect_false(skipped$done)
  rejected <- torchqtl_read_tile(normal, 1, offset = 5, block_variants = 1, maf_threshold = 0.1)
  expect_identical(dim(rejected$G), c(0L, 5L))
  expect_identical(rejected$next_offset, 6L)
  expect_true(rejected$done)
  only_missing <- d
  only_missing$pheno_coord <- d$pheno_coord[1, ]
  only_missing$pheno_coord$start <- only_missing$pheno_coord$end <- 101
  empty <- torchqtl_read_tile(prepare_torch_input_fixture(only_missing, cis_window = 0), 1)
  expect_identical(dim(empty$G), c(0L, 5L))
  expect_identical(empty$excluded$reason, "all_missing")
})

test_that("torch allele summaries follow strict thresholds and integer truncation", {
  G <- rbind(c(0.5, 0.5001, 1.5, 0), c(1.5, 1.5001, 2, 1), c(0, 0, 0, 0))
  actual <- torchqtl_allele_stats(G)
  expect_equal(actual$af, rowSums(G) / 8)
  expect_identical(actual$ma_samples, c(2L, 1L, 0L))
  # Row 1 truncates 2.0001 to 2; row 2 subtracts truncated 6.0001 from 8.
  expect_identical(actual$ma_count, c(2L, 2L, 0L))
})

test_that("host allele diagnostics match the float32 oracle away from numeric boundaries", {
  directory <- test_path("fixtures", "tensorqtl-v1.0.10")
  dosage <- read.delim(file.path(directory, "imputed_genotype.tsv"), check.names = FALSE)
  expected <- read.delim(file.path(directory, "alleles.tsv"), check.names = FALSE)
  # Integer dosage rows have exactly represented sums in either precision.
  selected <- c(1:4, 7:8)
  G <- as.matrix(dosage[selected, -1, drop = FALSE])
  actual <- torchqtl_allele_stats(G)
  expect_equal(actual$af, expected$af[selected], tolerance = 0)
  expect_identical(actual$ma_samples, expected$ma_samples[selected])
  expect_identical(actual$ma_count, expected$ma_count[selected])
})

test_that("torch input handles sample intersection and finite design validation", {
  d <- make_torch_input_fixture()
  input <- torchqtl_prepare_input(d$bigpheno, d$bigsnp, d$pheno_coord, cis_window = 2)
  expect_identical(input$sample_ids, d$bigpheno$rowData$sample_name)
  expect_identical(dim(input$C), c(6L, 0L))
  d$design <- data.frame(constant = 1, category = c("a", "a", "b", "b", "b"),
                         row.names = rownames(d$design))
  categorical <- prepare_torch_input_fixture(d)
  expect_identical(dim(categorical$C), c(5L, 1L))
  d$design$constant <- Inf
  expect_error(prepare_torch_input_fixture(d), "finite numeric")
  d$design$constant <- 1
  rownames(d$design)[1] <- "unknown"
  expect_error(prepare_torch_input_fixture(d), "IDs absent")
  d <- make_torch_input_fixture()
  d$bigsnp$map$marker.ID[2] <- "rs1"
  expect_error(prepare_torch_input_fixture(d), "variant IDs")
})

test_that("torch tile rejects nonfinite phenotypes and invalid dosage", {
  d <- make_torch_input_fixture()
  input <- prepare_torch_input_fixture(d, cis_window = 2)
  input$pheno[input$p_rows[1], 1] <- NA_real_
  expect_error(torchqtl_read_tile(input, 1), "nonfinite phenotype")
  d <- make_torch_input_fixture()
  input <- prepare_torch_input_fixture(d, cis_window = 2)
  input$geno[input$g_rows[1], 1] <- 3
  expect_error(torchqtl_read_tile(input, 1), "between 0 and 2")
})

test_that("public torch nominal scans agree across wrappers and Parquet output", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("CPU libtorch required")
  d <- make_torch_input_fixture(TRUE)
  args <- list(bigpheno = d$bigpheno, bigsnp = d$bigsnp, pheno_coord = d$pheno_coord,
               design_base = d$design, cis_window = 2, do_rint = TRUE, min_snps = 1L,
               engine = "torch", output_dir = NULL, torch_args = list(block_variants = 1L))
  memory <- do.call(marginalQTL, args)
  expect_identical(memory$marginal$snp, c("rs1", "rs2", "rs3", "rs5"))
  expect_identical(memory$lead$n_tested, c(3L, 0L))
  expect_identical(memory$metadata$engine, "torch")
  ids <- as.integer(sub("s", "", rownames(d$design)))
  dosage <- d$dosage[ids, 3]
  dosage[is.na(dosage)] <- mean(dosage, na.rm = TRUE)
  model <- lm(rint(d$expression[ids, 1]) ~ dosage + d$design)
  expect_equal(memory$marginal$beta[3], unname(coef(model)[2]), tolerance = 1e-5)
  args$output_dir <- tempfile()
  args$torch_args <- list(block_variants = 3L)
  disk <- do.call(bigQTL, c(args, list(n_geno_pcs = 0, n_pheno_pcs = 0, do_conditioning = FALSE)))
  actual <- as.data.frame(disk$marginal)
  actual <- actual[match(memory$marginal$snp, actual$snp), names(memory$marginal)]
  rownames(actual) <- NULL
  expect_equal(as.data.frame(actual), memory$marginal, tolerance = 1e-5)
  expect_equal(as.data.frame(arrow::read_parquet(file.path(args$output_dir, "torch", "lead.parquet"))),
               disk$lead)
  expect_error(do.call(marginalQTL, args), "not empty")
  expect_error(do.call(run_conditional_qtl, c(args, list(do_allbutone = TRUE, do_conditioning = FALSE))), "independent")
  args["output_dir"] <- list(NULL)
  args$min_snps <- 10
  expect_identical(do.call(marginalQTL, args)$marginal, fastqtl_nominal_template(FALSE, TRUE))
})

test_that("a failed torch scan can retry its output directory", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("CPU libtorch required")
  d <- make_torch_input_fixture()
  dir <- tempfile()
  run <- function() marginalQTL(d$bigpheno, d$bigsnp, d$pheno_coord, d$design,
                                min_snps = 1, engine = "torch", output_dir = dir,
                                torch_args = list(block_variants = 1L))
  old <- d$bigsnp$genotypes[1, 2]
  d$bigsnp$genotypes[1, 2] <- Inf
  expect_error(run(), "finite")
  expect_length(list.files(file.path(dir, "torch"), all.files = TRUE, no.. = TRUE), 0L)
  d$bigsnp$genotypes[1, 2] <- old
  expect_s3_class(run()$marginal, "Dataset")
})

test_that("torch wrapper defaults follow the requested mode", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("CPU libtorch required")
  d <- make_torch_input_fixture(TRUE)
  d$pheno_coord$chromosome <- "1"
  d$bigpheno$pheno[, 2L] <- c(1, 3, 5, 2, 1, 4)
  args <- list(bigpheno = d$bigpheno, bigsnp = d$bigsnp, pheno_coord = d$pheno_coord,
               design_base = d$design, cis_window = 2, engine = "torch", output_dir = NULL,
               torch_args = list(mode = "permutation", n_perm = 64L, lambda = 0))
  skip_if_not_installed("qvalue")
  direct <- do.call(run_conditional_qtl, args)
  marginal <- do.call(marginalQTL, args)
  wrapper <- do.call(bigQTL, c(args, list(n_geno_pcs = 0, n_pheno_pcs = 0)))
  expect_identical(marginal$lead, direct$lead)
  expect_identical(wrapper$lead, direct$lead)
  expect_identical(marginal$metadata$min_snps, 1L)
  expect_false(marginal$metadata$do_rint)
  args$do_rint <- TRUE
  args$min_snps <- 20L
  configured <- do.call(marginalQTL, args)
  expect_true(configured$metadata$do_rint)
  expect_identical(configured$metadata$min_snps, 20L)
  expect_true(all(configured$lead$status == "insufficient_cis"))
  args$torch_args <- list(mode = "independent")
  expect_error(do.call(marginalQTL, args), "Use run_conditional_qtl")
  expect_error(do.call(run_conditional_qtl, c(args, list(do_conditioning = FALSE))),
               "requires stepwise and all-but-one")
  expect_error(do.call(run_conditional_qtl, c(args, list(do_allbutone = FALSE))),
               "requires stepwise and all-but-one")
})
