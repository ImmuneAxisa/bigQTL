make_fastqtl_fixture <- function(coded = FALSE) {
  set.seed(140)
  n <- 80L
  ids <- paste0("s", seq_len(n))
  samples <- sample(seq_len(n), n - 6L)
  geno_order <- sample.int(n)
  pheno_order <- sample.int(n)
  dosage <- matrix(sample(0:4, n * 15L, replace = TRUE) / 2, nrow = n)
  covariate <- rnorm(n)
  dosage[, 2L] <- ifelse(runif(n) < 0.65, dosage[, 1L], dosage[, 2L])
  expression <- cbind(
    a = 1.4 * dosage[, 1L] - 0.9 * dosage[, 2L] + covariate + rnorm(n, sd = 0.09),
    b = -0.25 * dosage[, 4L] - covariate + rnorm(n, sd = 0.8),
    empty = rnorm(n)
  )
  rownames(expression) <- ids
  g <- dosage[geno_order, ]
  if (coded) {
    code <- rep(NA_real_, 256L)
    raw_codes <- c(200L, 19L, 17L, 98L, 33L)
    code[raw_codes + 1L] <- (0:4) / 2
    fbm <- bigstatsr::FBM.code256(n, ncol(dosage), code = code)
    fbm[,] <- matrix(as.raw(raw_codes[1 + 2 * g]), nrow = n)
  } else {
    fbm <- bigstatsr::as_FBM(g)
  }

  list(
    bigpheno = bigPheno(expression[pheno_order, ]),
    bigsnp = list(
      genotypes = fbm,
      fam = data.frame(sample.ID = ids[geno_order]),
      map = data.frame(
        chromosome = c(rep("1", 14L), "2"),
        physical.pos = c(110, 97, 90, 112, 111, 89, 92:96, 101:103, 100),
        marker.ID = paste0("rs", seq_len(15L))
      )
    ),
    pheno_coord = data.frame(
      pheno_name = c("b", "empty", "a"),
      chromosome = c("1", "3", "1"),
      start = c(80, 100, 100),
      end = c(102, 110, 122),
      strand = c("-", "+", "+")
    ),
    design = matrix(covariate[samples], ncol = 1L, dimnames = list(ids[samples], "covariate")),
    dosage = dosage[samples, ],
    expression = expression[samples, ]
  )
}

run_fastqtl_fixture <- function(fixture, ...) {
  fastqtl_cis(
    fixture$bigpheno, fixture$bigsnp, fixture$pheno_coord, fixture$design,
    cis_window = 10, ...
  )
}

test_that("native nominal results agree with lm across independent FBM row maps", {
  d <- make_fastqtl_fixture()
  result <- run_fastqtl_fixture(d)
  expected <- list(
    a = c(1:5, 7:14),
    b = 1:14
  )

  for (pheno in names(expected)) {
    out <- result$nominal[result$nominal$pheno == pheno, ]
    expect_setequal(out$snp, paste0("rs", expected[[pheno]]))
    for (j in expected[[pheno]]) {
      fit <- lm(d$expression[, pheno] ~ d$dosage[, j] + d$design[, 1L])
      coef <- summary(fit)$coefficients[2L, ]
      actual <- out[out$snp == paste0("rs", j), ]
      expect_equal(actual$beta, unname(coef[1L]), tolerance = 1e-10)
      expect_equal(actual$se, unname(coef[2L]), tolerance = 1e-10)
      expect_equal(actual$t_stat, unname(coef[3L]), tolerance = 1e-10)
      expect_equal(-log10(actual$pvalue), -log10(unname(coef[4L])), tolerance = 1e-8)
    }
  }

  expect_false("empty" %in% result$nominal$pheno)
  expect_equal(result$lead$n_cis[result$lead$pheno == "empty"], 0)
  expect_named(result$nominal,
               c("pheno", "chromosome", "snp", "beta", "se", "t_stat", "pvalue", "round"))
  expect_false(any(c("log_p", "cor") %in% names(result$lead)))
})

test_that("native cis scans decode arbitrary code256 dosages", {
  ordinary <- run_fastqtl_fixture(make_fastqtl_fixture())
  coded <- run_fastqtl_fixture(make_fastqtl_fixture(coded = TRUE), output_rows = 3L)
  expect_equal(coded$nominal, ordinary$nominal)
  expect_equal(coded$lead, ordinary$lead)
})

test_that("exact intervals include both endpoints and retain monomorphic rows", {
  d <- make_fastqtl_fixture()
  d$pheno_coord <- data.frame(pheno_name = "a", chromosome = "1",
                             start = 90, end = 92)
  geno_rows <- match(rownames(d$design), d$bigsnp$fam$sample.ID)
  dosage <- d$dosage[, 3]
  dosage[1] <- mean(dosage[-1])
  d$bigsnp$genotypes[geno_rows[1], 3] <- dosage[1]
  d$bigsnp$genotypes[geno_rows, 7] <- 1
  result <- fastqtl_cis(d$bigpheno, d$bigsnp, d$pheno_coord, d$design, cis_window = 0)
  expect_identical(result$nominal$snp, c("rs3", "rs7"))
  expect_true(is.na(result$nominal$pvalue[2]))
  expect_equal(result$lead$n_cis, 2L)
  expect_equal(result$lead$n_tested, 1L)

  fit <- lm(d$expression[, "a"] ~ dosage + d$design[, 1])
  expect_equal(result$nominal$beta[1], unname(coef(fit)[2]))

  perm <- fastqtl_cis(d$bigpheno, d$bigsnp, d$pheno_coord, d$design,
                     cis_window = 0, mode = "permutation", n_perm = 64L,
                     output_rows = 1L)
  expect_identical(perm$nominal$snp, c("rs3", "rs7"))
  expect_true(all(is.na(perm$nominal[2, c("cor", "p_perm", "p_beta", "p_emp2")])))
  expect_equal(perm$lead$n_tested, 1L)
})

test_that("fixed permutations report SNP-wise and locus-wide probabilities", {
  d <- make_fastqtl_fixture()
  set.seed(100)
  n <- nrow(d$design)
  permutations <- replicate(80L, sample.int(n))
  result <- run_fastqtl_fixture(d, mode = "permutation", fixed_permutations = permutations)

  for (pheno in c("a", "b")) {
    coords <- d$pheno_coord[d$pheno_coord$pheno_name == pheno, ]
    cis <- which(d$bigsnp$map$chromosome == coords$chromosome &
                   d$bigsnp$map$physical.pos >= coords$start - 10 &
                   d$bigsnp$map$physical.pos <= coords$end + 10)
    out <- result$nominal[result$nominal$pheno == pheno, ]
    expect_setequal(out$snp, d$bigsnp$map$marker.ID[cis])
    cis <- match(out$snp, d$bigsnp$map$marker.ID)
    y <- d$expression[, pheno]
    covariate <- d$design[, 1L]
    t_statistics <- function(response) {
      vapply(cis, function(j) {
        dosage <- d$dosage[, j]
        summary(lm(response ~ dosage + covariate))$coefficients["dosage", "t value"]
      }, numeric(1L))
    }
    observed <- t_statistics(y)
    null <- apply(permutations, 2L, function(index) t_statistics(y[index]))^2
    maxima <- apply(null, 2L, max)
    tolerance <- 2^-30
    differences <- null - observed^2
    own_exceedances <- rowSums(differences > tolerance) +
      rowSums(differences > -tolerance & differences <= tolerance) / 2
    df <- length(y) - 3L
    observed_cor <- sqrt(observed^2 / (observed^2 + df))
    null_max_cor <- sqrt(maxima / (maxima + df))
    locus_exceedances <- rowSums(outer(
      observed_cor * (1 - 8 * .Machine$double.eps), null_max_cor, `<=`))
    expect_equal(out$p_perm, (1 + own_exceedances) / (1 + ncol(null)))
    expect_equal(out$p_emp2, (1 + locus_exceedances) / (1 + ncol(null)))
    expect_true(all(out$p_emp2 >= out$p_perm))
    expect_true(any(out$p_emp2 > out$p_perm))
    expect_false("log_p" %in% names(out))

    lead <- result$lead[result$lead$pheno == pheno, ]
    lead_index <- match(lead$snp, out$snp)
    expect_identical(lead$p_emp2, out$p_emp2[lead_index])
    expect_false("p_empirical" %in% names(lead))
    expect_equal(lead$p_emp2, (lead$exceedances + 1) / (1 + ncol(null)))
    expect_equal(lead$p_beta, out$p_beta[lead_index])
    expect_true(all(is.finite(out$p_beta) & out$p_beta >= 0 & out$p_beta <= 1))
    expect_true(all(diff(out$p_beta[order(out$pvalue)]) >= 0))
    nominal_df <- nrow(d$design) - 3L
    r_squared <- observed^2 / (observed^2 + nominal_df)
    expect_equal(out$cor, sign(observed) * sqrt(r_squared), tolerance = 1e-10)
    p_effective <- pf(lead$effective_df * r_squared / (1 - r_squared),
                      1, lead$effective_df, lower.tail = FALSE)
    expect_equal(out$p_beta, pbeta(p_effective, lead$shape1, lead$shape2))
  }
})

test_that("locus empirical p uses FastQTL correlation comparisons, not PLINK t-squared fuzz", {
  ids <- paste0("s", 1:6)
  dosage <- c(0, 0, 1, 1, 2, 2)
  y <- c(1, -1, 2, 0, 1, -1) + 1e-6 * (dosage - mean(dosage))
  # Both fixed permutations have zero correlation in exact arithmetic.
  # The observed squared t is positive but smaller than PLINK's 2^-30 fuzz.
  shuffle <- c(1L, 5L, 2L, 6L, 3L, 4L)
  perms <- cbind(shuffle, shuffle)
  geno <- bigstatsr::as_FBM(matrix(dosage, ncol = 1L))
  pheno <- bigPheno(matrix(y, ncol = 1L, dimnames = list(ids, "trait")))
  bigsnp <- list(genotypes = geno, fam = data.frame(sample.ID = ids),
                 map = data.frame(marker.ID = "rs1", chromosome = "1", physical.pos = 10L))
  coords <- data.frame(pheno_name = "trait", chromosome = "1", start = 10L, end = 10L)
  out <- fastqtl_cis(pheno, bigsnp, coords, cis_window = 0, mode = "permutation",
                     fixed_permutations = perms)
  observed <- summary(lm(y ~ dosage))$coefficients[2L, "t value"]
  expect_true(observed^2 > 0 && observed^2 < 2^-30)
  expect_equal(out$nominal$p_emp2, 1 / 3)
  expect_identical(out$lead$p_emp2, out$nominal$p_emp2)
  expect_equal(out$lead$exceedances, 0L)
  expect_false("p_empirical" %in% names(out$lead))
})

test_that("nearly perfect fits retain finite standard errors and permutation counts", {
  d <- make_fastqtl_fixture(coded = TRUE)
  d$pheno_coord <- data.frame(pheno_name = "a", chromosome = "1", start = 110, end = 110)
  # Keep the reference tail probability above double-precision underflow.
  samples <- seq_len(36L)
  d$design <- d$design[samples, , drop = FALSE]
  rows <- match(rownames(d$design), d$bigpheno$rowData$sample_name)
  dosage <- d$dosage[samples, 1L]
  covariate <- d$design[, 1L]
  y <- -2 * dosage + covariate + 1e-8 * sin(seq_along(dosage))
  d$bigpheno$pheno[rows, 1L] <- y

  set.seed(101L)
  n <- length(y)
  permutations <- cbind(seq_len(n), replicate(39L, sample.int(n)))
  result <- fastqtl_cis(
    d$bigpheno, d$bigsnp, d$pheno_coord, d$design, cis_window = 0,
    mode = "permutation", fixed_permutations = permutations, return_nominal = TRUE
  )
  fit <- lm(y ~ dosage + covariate)
  reference <- summary(fit)$coefficients["dosage", ]
  p <- 2 * pt(abs(reference[3L]), df.residual(fit), lower.tail = FALSE)
  expect_identical(result$nominal$snp, "rs1")
  expect_equal(result$nominal$beta, unname(reference[1L]), tolerance = 1e-10)
  expect_equal(result$nominal$se / unname(reference[2L]), 1, tolerance = 1e-6)
  expect_equal(result$nominal$pvalue / unname(p), 1, tolerance = 1e-5)
  expected <- 2 / (ncol(permutations) + 1L)
  expect_equal(result$lead$p_emp2, expected)
  expect_equal(result$nominal$p_perm, 1.5 / (ncol(permutations) + 1L))
  expect_equal(result$nominal$p_emp2, expected)
})

test_that("permutation results are stable under worker and phenotype order changes", {
  d <- make_fastqtl_fixture()
  one <- run_fastqtl_fixture(d, mode = "permutation", n_perm = 64L, seed = 41L)
  d$pheno_coord <- d$pheno_coord[rev(seq_len(nrow(d$pheno_coord))), ]
  two <- run_fastqtl_fixture(d, mode = "permutation", n_perm = 64L, seed = 41L,
                             threads = 2L, output_rows = 3L)
  sort_leads <- function(out) {
    lead <- out$lead[order(out$lead$round, out$lead$pheno), ]
    rownames(lead) <- NULL
    lead
  }
  expect_identical(sort_leads(one), sort_leads(two))
  sort_nominal <- function(out) {
    nominal <- out$nominal[order(out$nominal$round, out$nominal$pheno, out$nominal$snp), ]
    rownames(nominal) <- NULL
    nominal
  }
  expect_identical(sort_nominal(one), sort_nominal(two))
  bounded <- run_fastqtl_fixture(d, mode = "permutation", n_perm = 64L, seed = 41L,
                                 threads = 2L, block_bytes = 5000)
  expect_identical(sort_leads(one), sort_leads(bounded))
  expect_identical(sort_nominal(one), sort_nominal(bounded))
  lead_only <- run_fastqtl_fixture(d, mode = "permutation", n_perm = 64L, seed = 41L,
                                  return_nominal = FALSE)
  expect_null(lead_only$nominal)
  expect_identical(sort_leads(one), sort_leads(lead_only))
  expect_error(run_fastqtl_fixture(d, mode = "permutation", n_perm = 64L,
                                   block_bytes = 1), "block_bytes is too small")
})

test_that("conditioning on the first discovered dosage exposes a second signal", {
  d <- make_fastqtl_fixture()
  d$pheno_coord <- d$pheno_coord[d$pheno_coord$pheno_name == "a", ]
  result <- run_fastqtl_fixture(
    d, mode = "permutation", n_perm = 100L, seed = 14L,
    conditional_rounds = 2L
  )
  expect_equal(as.character(head(result$lead$snp, 2L)), c("rs1", "rs2"))
  expect_equal(diff(head(result$lead$round, 2L)), 1)
})

test_that("streamed Parquet output agrees with in-memory scans across batches and rounds", {
  d <- make_fastqtl_fixture()
  d$pheno_coord[d$pheno_coord$pheno_name == "empty", "chromosome"] <- "contig/2"
  d$bigsnp$map$chromosome[15L] <- "contig/2"
  d$bigsnp$map$marker.ID[15L] <- "rs\u03b2"
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE))
  run <- function(path = NULL, output_rows = 1000000L, threads = 1L, batch_size = 128L) {
    run_fastqtl_fixture(d, mode = "permutation", n_perm = 64L, seed = 41L,
                        conditional_rounds = 2L,
                        batch_size = batch_size, output_dir = path,
                        output_rows = output_rows, threads = threads)
  }
  sorted_nominal <- function(rows) {
    rows <- as.data.frame(rows)
    rows <- as.data.frame(rows[order(rows$round, rows$pheno, rows$snp), names(expected$nominal)])
    rownames(rows) <- NULL
    rows
  }
  expected <- run()
  small <- run(output_rows = 3L, threads = 2L)
  streamed <- run(path, output_rows = 3L, threads = 2L, batch_size = 1L)
  invisible(gc())
  expect_identical(small$nominal, expected$nominal)
  expect_identical(small$lead, expected$lead)
  expect_identical(streamed$lead, expected$lead)
  expect_s3_class(streamed$nominal, "Dataset")
  expect_setequal(names(streamed$nominal), c(
    "pheno", "chromosome", "snp", "beta", "se", "t_stat", "pvalue", "round",
    "cor", "p_perm", "p_beta", "p_emp2", "analysis", "step", "conditioning_snps", "indep"
  ))
  expect_error(run(path), "not empty")
  expect_identical(sorted_nominal(streamed$nominal), sorted_nominal(expected$nominal))
  nominal_path <- file.path(path, "fastqtl", "stepwise")
  parts <- list.files(nominal_path, pattern = "^part-.*[.]parquet$", recursive = TRUE)
  expect_true(any(grepl("^chromosome=1/round=1/", parts)))
  expect_true(any(grepl("^chromosome=contig%2F2/round=0/", parts)))
  expect_gt(sum(grepl("^chromosome=1/round=0/", parts)), 2L)
  rows_per_part <- vapply(file.path(nominal_path, parts), function(part) {
    nrow(arrow::read_parquet(part, as_data_frame = FALSE))
  }, numeric(1L))
  expect_true(all(rows_per_part > 0L & rows_per_part <= 3L))
  expect_equal(sum(rows_per_part), nrow(expected$nominal))
  persisted_lead <- as.data.frame(arrow::read_parquet(file.path(path, "fastqtl", "lead.parquet")))
  expect_equal(persisted_lead, expected$lead, ignore_attr = "row.names")
})

test_that("output_rows must be a positive integer", {
  d <- make_fastqtl_fixture()
  for (invalid in list(0, -1, 1.5, NA, Inf, c(1L, 2L))) {
    expect_error(run_fastqtl_fixture(d, output_rows = invalid), "output_rows")
  }
})

test_that("file output writes the lead summary even when there are no SNP batches", {
  d <- make_fastqtl_fixture()
  d$pheno_coord <- d$pheno_coord[d$pheno_coord$pheno_name == "empty", ]
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE))
  expected <- run_fastqtl_fixture(d)
  streamed <- run_fastqtl_fixture(d, output_dir = path, output_rows = 1L)
  expect_identical(streamed$nominal, expected$nominal)
  expect_equal(nrow(streamed$nominal), 0L)
  expect_identical(streamed$lead, expected$lead)
  expect_identical(list.files(path, recursive = TRUE), "fastqtl/lead.parquet")
})

test_that("a failed Parquet write discards its partial file and aborts the scan", {
  skip_if_not("local_mocked_bindings" %in% getNamespaceExports("testthat"))
  d <- make_fastqtl_fixture(coded = TRUE)
  failed <- tempfile()
  recovered <- tempfile()
  on.exit(unlink(c(failed, recovered), recursive = TRUE))
  write_parquet <- arrow::write_parquet
  writes <- 0L
  local_mocked_bindings(write_parquet = function(x, sink, ...) {
    writes <<- writes + 1L
    if (writes == 1L) invisible(gc())
    if (writes == 2L) {
      writeLines("incomplete Parquet output", sink)
      stop("injected Parquet failure")
    }
    write_parquet(x, sink, ...)
  }, .package = "arrow")
  run <- function(path = NULL) {
    run_fastqtl_fixture(d, mode = "permutation", n_perm = 64L, threads = 2L,
                        output_dir = path, output_rows = 3L)
  }

  expect_error(run(failed), "injected Parquet failure")
  expect_identical(writes, 2L)
  remaining <- list.files(failed, recursive = TRUE, all.files = TRUE)
  expect_length(remaining, 1L)
  expect_match(remaining, "/part-.*[.]parquet$")
  invisible(gc())
  out <- run(recovered)
  expected <- run()
  expect_identical(out$lead, expected$lead)
  expect_equal(nrow(as.data.frame(out$nominal)), nrow(expected$nominal))
})

test_that("the pinned FastQTL CLI matches the FBM calculation on the same dosages", {
  executable <- Sys.getenv("FASTQTL_BIN")
  skip_if(!nzchar(executable), "set FASTQTL_BIN to the pinned FastQTL v2.184_gtex executable")
  bgzip <- Sys.getenv("BGZIP", unset = Sys.which("bgzip"))
  tabix <- Sys.getenv("TABIX", unset = Sys.which("tabix"))
  skip_if(!nzchar(bgzip) || !nzchar(tabix), "set BGZIP and TABIX for the CLI fixture")

  run_cli <- function(command, args, stdout = TRUE) {
    output <- system2(command, args, stdout = stdout, stderr = TRUE)
    if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
    output
  }

  d <- make_fastqtl_fixture(coded = TRUE)
  d$pheno_coord <- d$pheno_coord[d$pheno_coord$pheno_name != "empty", ]
  # Keep the CLI phenotype order explicit so its global RNG consumes the same
  # draws as the index generator below.
  d$pheno_coord <- d$pheno_coord[match(c("a", "b"), d$pheno_coord$pheno_name), ]
  tss <- with(d$pheno_coord, ifelse(strand == "-", end, start))
  d$pheno_coord$start <- d$pheno_coord$end <- tss
  work <- tempfile("fastqtl-reference-")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  vcf <- file.path(work, "fixture.vcf")
  bed <- file.path(work, "fixture.bed")
  cov <- file.path(work, "fixture.cov")
  nom <- file.path(work, "nominal.tsv")
  perm <- file.path(work, "permutation.tsv")
  log <- file.path(work, "fastqtl.log")
  ids <- rownames(d$design)
  tab <- function(fields) paste(fields, collapse = "\t")
  map <- d$bigsnp$map
  variant_order <- order(map$chromosome, map$physical.pos)
  number <- function(x) formatC(x, digits = 16L, format = "f")
  writeLines(c(
    "##fileformat=VCFv4.2",
    '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Alternate allele dosage">',
    tab(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ids)),
    vapply(variant_order, function(j) {
      tab(c(map$chromosome[j], map$physical.pos[j], map$marker.ID[j],
            "A", "G", ".", "PASS", ".", "DS", d$dosage[, j]))
    }, character(1))
  ), vcf)
  writeLines(c(
    tab(c("#Chr", "start", "end", "TargetID", ids)),
    vapply(seq_len(nrow(d$pheno_coord)), function(j) {
      coord <- d$pheno_coord[j, ]
      tss <- if (coord$strand == "-") coord$end else coord$start
      tab(c(coord$chromosome, tss - 1L, tss, coord$pheno_name,
            number(d$expression[, coord$pheno_name])))
    }, character(1))
  ), bed)
  writeLines(c(tab(c("id", ids)), tab(c("covariate", number(d$design[, 1L])))), cov)
  run_cli(bgzip, shQuote(vcf))
  run_cli(bgzip, shQuote(bed))
  run_cli(tabix, c("-p", "vcf", shQuote(paste0(vcf, ".gz"))))
  run_cli(tabix, c("-p", "bed", shQuote(paste0(bed, ".gz"))))
  args <- c("--vcf", shQuote(paste0(vcf, ".gz")), "--bed", shQuote(paste0(bed, ".gz")),
            "--cov", shQuote(cov), "--window", "10", "--log", shQuote(log),
            "--region", "1:80-120", "--seed", "71")
  run_cli(executable, c(args, "--out", shQuote(nom)))
  ref <- read.table(nom, col.names = c(
    "pheno", "snp", "distance", "ma_samples", "ma_count", "maf", "p", "beta", "se"
  ))
  result <- run_fastqtl_fixture(d)$nominal
  ref_key <- paste(ref$pheno, ref$snp)
  key <- paste(result$pheno, result$snp)
  expect_setequal(key, ref_key)
  ref <- ref[match(key, ref_key), ]
  expect_true(all(abs(ref$beta - result$beta) <= 1e-6 + 1e-5 * abs(ref$beta)))
  expect_true(all(abs(ref$se - result$se) <= 1e-6 + 1e-5 * abs(ref$se)))
  expect_lt(max(abs(log10(ref$p) - log10(result$pvalue))), 1e-3)

  compiler <- Sys.which("g++")
  if (!nzchar(compiler) || Sys.info()[["sysname"]] != "Linux") return(invisible(NULL))
  source <- file.path(work, "shuffle.cpp")
  shuffle <- file.path(work, "shuffle")
  n_perm <- 300L
  # A separate executable reproduces the pinned Linux CLI's std::random_shuffle
  # for a frozen seed. The production engine uses its own per-phenotype RNG.
  writeLines(c(
    "#include <algorithm>",
    "#include <cstdlib>",
    "#include <iostream>",
    "#include <numeric>",
    "#include <vector>",
    "int main(int argc, char **argv) {",
    "  if (argc != 3) return 1;",
    "  std::vector<int> index(std::atoi(argv[1]));",
    "  std::srand(71);",
    "  for (int p = 0; p < std::atoi(argv[2]); ++p) {",
    "    std::iota(index.begin(), index.end(), 1);",
    "    std::random_shuffle(index.begin(), index.end());",
    "    for (int j : index) std::cout << j << ' ';",
    "    std::cout << '\\n';",
    "  }",
    "}"
  ), source)
  run_cli(compiler, c("-std=c++11", shQuote(source), "-o", shQuote(shuffle)))
  values <- run_cli(shuffle, c(length(ids), n_perm * nrow(d$pheno_coord)))
  indices <- matrix(scan(text = values, quiet = TRUE, what = integer()), nrow = length(ids))
  run_cli(executable, c(args, "--permute", n_perm, "--out", shQuote(perm)))
  ref <- read.table(perm, col.names = c(
    "pheno", "n_cis", "shape1", "shape2", "df", "p_df", "snp", "distance",
    "ma_samples", "ma_count", "maf", "ref_factor", "p", "beta", "se",
    "p_empirical", "p_beta"
  ))
  for (j in seq_len(nrow(ref))) {
    phenotype <- ref$pheno[j]
    fixture <- d
    fixture$pheno_coord <- d$pheno_coord[d$pheno_coord$pheno_name == phenotype, ]
    columns <- seq_len(n_perm) + (j - 1L) * n_perm
    lead <- run_fastqtl_fixture(
      fixture, mode = "permutation", fixed_permutations = indices[, columns]
    )$lead
    expect_equal(lead$snp, ref$snp[j])
    expect_equal(lead$n_cis, ref$n_cis[j])
    expect_lt(abs(lead$p_emp2 - ref$p_empirical[j]), 1e-6)
    expect_lt(abs(log10(lead$p_beta) - log10(ref$p_beta[j])), 0.02)
  }
})

test_that("native scans read both FBMs with R extraction disabled", {
  d <- make_fastqtl_fixture(coded = TRUE)
  invisible(capture.output(base::trace(
    "[", signature = "FBM", where = asNamespace("bigstatsr"),
    tracer = quote(stop("R-side FBM extraction invoked")), print = FALSE
  )))
  on.exit(invisible(capture.output(base::untrace(
    "[", signature = "FBM", where = asNamespace("bigstatsr")
  ))), add = TRUE)
  expect_error(d$bigpheno$pheno[1L, 1L], "R-side FBM extraction invoked")
  expect_error(d$bigsnp$genotypes[1L, 1L], "R-side FBM extraction invoked")
  expect_gt(nrow(run_fastqtl_fixture(d, threads = 2L)$nominal), 0L)
  perm <- run_fastqtl_fixture(d, mode = "permutation", n_perm = 64L,
                             conditional_rounds = 2L, do_allbutone = TRUE,
                             threads = 2L)
  expect_equal(max(perm$lead$round), 1L)
  expect_setequal(unique(perm$allbutone$indep), 1:2)
})
