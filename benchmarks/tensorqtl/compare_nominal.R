#!/usr/bin/env Rscript
# Exercise the public marginal workflow against the pinned Python release.
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% 3:4) {
    stop("Usage: Rscript benchmarks/tensorqtl/compare_nominal.R <prepared directory> <reference nominal.tsv> <new report.json> [cpu|cuda[:N]|mps]")
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  root <- normalizePath(file.path(dirname(script), "../.."), mustWork = TRUE)
  pkgload::load_all(root, quiet = TRUE)
  device <- torchqtl_device(if (length(args) == 4L) args[4L] else "cpu")
  if (file.exists(args[3L])) stop("Report already exists: ", args[3L])
  directory <- normalizePath(args[1L], mustWork = TRUE)
  reference_file <- normalizePath(args[2L], mustWork = TRUE)
  read_input <- function(name) read.delim(file.path(directory, name), check.names = FALSE)
  manifest <- jsonlite::read_json(file.path(directory, "inputs.json"), simplifyVector = TRUE)
  samples <- read_input("samples.tsv")$sample_name
  expression <- read_input("expression.tsv")
  C <- read_input("covariates.tsv")
  design <- as.matrix(C[, -1L, drop = FALSE])
  rownames(design) <- C$sample_name
  coords <- read_input("coordinates.tsv")
  map <- read_input("variants.tsv")
  stopifnot(identical(samples, expression$sample_name), identical(samples, rownames(design)))
  geno <- bigstatsr::FBM(length(samples), nrow(map), type = "float")
  dosage_file <- file(file.path(directory, "dosages.f32"), "rb")
  on.exit(close(dosage_file), add = TRUE)
  for (start in seq.int(1L, nrow(map), by = 1024L)) {
    columns <- seq.int(start, min(start + 1023L, nrow(map)))
    n <- length(samples) * length(columns)
    dosage <- readBin(dosage_file, "double", n = n, size = 4L, endian = "little")
    stopifnot(length(dosage) == n)
    geno[, columns] <- matrix(dosage, nrow = length(samples))
  }
  stopifnot(!length(readBin(dosage_file, "double", n = 1L, size = 4L)))
  bigsnp <- list(genotypes = geno, fam = data.frame(sample.ID = samples), map = map)
  bigpheno <- list(pheno = bigstatsr::as_FBM(as.matrix(expression[, -1L, drop = FALSE])),
                   rowData = data.frame(sample_name = samples),
                   colData = data.frame(pheno_name = colnames(expression)[-1L]))
  torch::torch_set_num_threads(1L)
  scan <- function(block_variants, output_dir = NULL) {
    fit <- marginalQTL(bigpheno, bigsnp, coords, design, cis_window = manifest$cis_window,
                       do_rint = FALSE, min_snps = 1L, output_dir = output_dir, engine = "torch",
                       torch_args = list(block_variants = block_variants, device = device))
    rows <- as.data.frame(fit$marginal)
    df <- fit$metadata$df
    data.frame(variant_id = rows$snp, phenotype_id = rows$pheno,
               cor = rows$t_stat / sqrt(df + rows$t_stat^2), beta = rows$beta,
               se = rows$se, t_stat = rows$t_stat, pvalue = rows$pvalue)
  }
  elapsed <- system.time(actual <- scan(127L))[["elapsed"]]
  parquet_dir <- tempfile("torch-nominal-")
  on.exit(unlink(parquet_dir, recursive = TRUE), add = TRUE)
  parquet_seconds <- system.time(alternate <- scan(1024L, parquet_dir))[["elapsed"]]
  key <- function(x) paste(x$phenotype_id, x$variant_id, sep = "\t")
  stopifnot(!anyDuplicated(key(actual)), !anyDuplicated(key(alternate)),
            setequal(key(actual), key(alternate)))
  alternate <- alternate[match(key(actual), key(alternate)), ]
  expected <- read.delim(reference_file, check.names = FALSE)
  stopifnot(!anyDuplicated(key(expected)), setequal(key(actual), key(expected)))
  expected <- expected[match(key(actual), key(expected)), ]
  native_seconds <- system.time(native <- marginalQTL(
    bigpheno, bigsnp, coords, design, cis_window = manifest$cis_window,
    do_rint = FALSE, min_snps = 1L, output_dir = NULL, engine = "fastqtl"
  ))[["elapsed"]]
  native_rows <- as.data.frame(native$stepwise)
  names(native_rows)[match(c("pheno", "snp"), names(native_rows))] <- c("phenotype_id", "variant_id")
  stopifnot(!anyDuplicated(key(native_rows)), setequal(key(actual), key(native_rows)))
  native_rows <- native_rows[match(key(actual), key(native_rows)), ]
  columns <- c("cor", "beta", "se", "t_stat", "pvalue")
  for (name in columns) stopifnot(identical(is.na(actual[[name]]), is.na(expected[[name]])))
  max_error <- function(x, y) {
    good <- is.finite(x) & is.finite(y)
    if (!any(good)) return(NA_real_)
    max(abs(x[good] - y[good]))
  }
  errors <- setNames(lapply(columns, function(name) max_error(actual[[name]], expected[[name]])), columns)
  errors$neg_log10_p <- max_error(-log10(actual$pvalue), -log10(expected$pvalue))
  worst <- lapply(c("cor", "beta", "se", "t_stat", "neg_log10_p"), function(name) {
    observed <- if (name == "neg_log10_p") -log10(actual$pvalue) else actual[[name]]
    reference <- if (name == "neg_log10_p") -log10(expected$pvalue) else expected[[name]]
    finite <- which(is.finite(observed) & is.finite(reference))
    if (!length(finite)) return(NULL)
    i <- finite[which.max(abs(observed[finite] - reference[finite]))]
    list(statistic = name, phenotype = actual$phenotype_id[i], variant = actual$variant_id[i],
         observed = observed[i], reference = reference[i])
  })
  tile_errors <- setNames(lapply(columns, function(name) max_error(actual[[name]], alternate[[name]])), columns)
  native_fields <- c("beta", "se", "t_stat")
  native_errors <- setNames(lapply(native_fields, function(name)
    max_error(actual[[name]], native_rows[[name]])), native_fields)
  native_errors$neg_log10_p <- max_error(-log10(actual$pvalue), -log10(native_rows$pvalue))
  # Fixed acceptance limits for CPU float32 regression on this engineering
  # comparison. Decisions at thresholds are validated in later chunks.
  limits <- c(cor = 1e-5, beta = 1e-4, se = 1e-4, t_stat = 1e-4, neg_log10_p = 1e-3)
  passed <- all(vapply(names(limits), function(name) errors[[name]] <= limits[[name]], logical(1L)))
  tile_passed <- all(vapply(tile_errors, function(x) x <= 1e-5, logical(1L)))
  report <- list(
    passed = passed && tile_passed, pairs = nrow(actual), phenotypes = nrow(coords),
    samples = length(samples), covariates = ncol(design), df = length(samples) - ncol(design) - 2L,
    entry_point = "marginalQTL", output_modes = c("in-memory", "Parquet"),
    precision = "float32", device = device, block_variants = c(127L, 1024L),
    elapsed_first_scan_seconds = elapsed, elapsed_parquet_scan_seconds = parquet_seconds,
    native = list(elapsed_seconds = native_seconds, max_absolute_error = native_errors),
    max_absolute_error = errors, worst_rows = worst,
    acceptance_limits = as.list(limits), max_tile_difference = tile_errors,
    input_manifest_sha256 = digest::digest(file = file.path(directory, "inputs.json"), algo = "sha256"),
    reference_sha256 = digest::digest(file = reference_file, algo = "sha256"),
    sources_sha256 = lapply(setNames(c("torch_input.R", "torch_core.R", "torch_scan.R", "bigQTL.R"), c("torch_input.R", "torch_core.R", "torch_scan.R", "bigQTL.R")),
                           function(name) digest::digest(file = file.path(root, "R", name), algo = "sha256")),
    session = capture.output(sessionInfo()), torch_version = as.character(packageVersion("torch"))
  )
  jsonlite::write_json(report, args[3L], auto_unbox = TRUE, pretty = TRUE, digits = 17)
  print(report[c("passed", "pairs", "max_absolute_error", "max_tile_difference")])
  if (!report$passed) stop("Nominal comparison failed; see report: ", args[3L])
}
main()
