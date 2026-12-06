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
