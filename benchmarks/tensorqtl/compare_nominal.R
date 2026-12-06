#!/usr/bin/env Rscript
# Engineering comparison for chunks 1A/1B, using the internal FBM and dense
# interfaces before public torch dispatch is added in chunk 1C.
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) {
    stop("Usage: Rscript benchmarks/tensorqtl/compare_nominal.R <prepared directory> <reference nominal.tsv> <new report.json>")
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  root <- normalizePath(file.path(dirname(script), "../.."), mustWork = TRUE)
  for (name in c("fastqtl.R", "torch_input.R", "torch_core.R")) source(file.path(root, "R", name))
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
  input <- torchqtl_prepare_input(bigpheno, bigsnp, coords, design, cis_window = manifest$cis_window)
  torch::torch_set_num_threads(1L)
  projection <- torchqtl_residualizer(input$C, length(samples))
  scan <- function(block_variants) {
    rows <- list()
    for (phenotype_index in seq_along(input$phenotype_ids)) {
      offset <- 1L
      repeat {
        tile <- torchqtl_read_tile(input, phenotype_index, offset = offset,
                                   block_variants = block_variants)
        if (nrow(tile$G)) {
          fit <- torchqtl_nominal(tile$G, tile$Y, residualizer = projection)
          rows[[length(rows) + 1L]] <- data.frame(
            variant_id = rownames(tile$G), phenotype_id = rownames(tile$Y),
            cor = as.numeric(fit$cor), beta = as.numeric(fit$beta),
            se = as.numeric(fit$se), t_stat = as.numeric(fit$t_stat), pvalue = as.numeric(fit$pvalue)
          )
        }
        if (tile$done) break
        offset <- tile$next_offset
      }
    }
    do.call(rbind, rows)
  }
  elapsed <- system.time(actual <- scan(127L))[["elapsed"]]
  alternate <- scan(1024L)
  key <- function(x) paste(x$phenotype_id, x$variant_id, sep = "\t")
  stopifnot(!anyDuplicated(key(actual)), identical(key(actual), key(alternate)))
  expected <- read.delim(reference_file, check.names = FALSE)
  stopifnot(!anyDuplicated(key(expected)), setequal(key(actual), key(expected)))
  expected <- expected[match(key(actual), key(expected)), ]
  columns <- c("cor", "beta", "se", "t_stat", "pvalue")
  for (name in columns) stopifnot(identical(is.na(actual[[name]]), is.na(expected[[name]])))
  max_error <- function(x, y) {
    good <- is.finite(x) & is.finite(y)
    if (!any(good)) return(NA_real_)
    max(abs(x[good] - y[good]))
  }
  errors <- setNames(lapply(columns, function(name) max_error(actual[[name]], expected[[name]])), columns)
  errors$neg_log10_p <- max_error(-log10(actual$pvalue), -log10(expected$pvalue))
  tile_errors <- setNames(lapply(columns, function(name) max_error(actual[[name]], alternate[[name]])), columns)
  # Fixed acceptance limits for CPU float32 regression on this engineering
  # comparison. Decisions at thresholds are validated in later chunks.
  limits <- c(cor = 1e-5, beta = 1e-4, se = 1e-4, t_stat = 1e-4, neg_log10_p = 1e-3)
  passed <- all(vapply(names(limits), function(name) errors[[name]] <= limits[[name]], logical(1L)))
  tile_passed <- all(vapply(tile_errors, function(x) x <= 1e-5, logical(1L)))
  report <- list(
    passed = passed && tile_passed, pairs = nrow(actual), phenotypes = nrow(coords),
    samples = length(samples), covariates = ncol(input$C), df = projection$df,
    precision = "float32", device = "cpu", block_variants = c(127L, 1024L),
    elapsed_first_scan_seconds = elapsed, max_absolute_error = errors,
    acceptance_limits = as.list(limits), max_tile_difference = tile_errors,
    input_manifest_sha256 = digest::digest(file = file.path(directory, "inputs.json"), algo = "sha256"),
    reference_sha256 = digest::digest(file = reference_file, algo = "sha256"),
    sources_sha256 = lapply(setNames(c("torch_input.R", "torch_core.R"), c("torch_input.R", "torch_core.R")),
                           function(name) digest::digest(file = file.path(root, "R", name), algo = "sha256")),
    session = capture.output(sessionInfo()), torch_version = as.character(packageVersion("torch"))
  )
  jsonlite::write_json(report, args[3L], auto_unbox = TRUE, pretty = TRUE, digits = 17)
  print(report[c("passed", "pairs", "max_absolute_error", "max_tile_difference")])
  if (!report$passed) stop("CPU comparison failed; see report: ", args[3L])
}
main()
