#!/usr/bin/env Rscript
# Compare every term of the public joint model with the pinned Python release.
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% 3:4) {
    stop("Usage: compare_interaction.R <prepared directory> <reference directory> <new report.json> [cpu|cuda[:N]|mps]")
  }
  device <- if (length(args) == 4L) args[4L] else "cpu"
  if (file.exists(args[3])) stop("Report already exists")
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  root <- normalizePath(file.path(dirname(script), "../.."))
  pkgload::load_all(root, quiet = TRUE)
  device <- torchqtl_device(device)
  read_tab <- function(directory, name) read.delim(file.path(directory, paste0(name, ".tsv")),
                                                   check.names = FALSE, stringsAsFactors = FALSE)
  read_manifest <- function(...) jsonlite::read_json(file.path(...), simplifyVector = TRUE)
  oracle <- read_manifest(args[2], "manifest.json")
  policy <- read_manifest(root, "tests/testthat/fixtures/tensorqtl-v1.0.10/manifest.json")$tolerances
  sha <- function(path) digest::digest(file = path, algo = "sha256")
  verify <- function(directory, hashes) {
    for (name in names(hashes)) {
      if (!identical(sha(file.path(directory, name)), hashes[[name]])) stop("Hash mismatch: ", name)
    }
  }
  verify(args[1], oracle$input_hashes)
  verify(args[2], oracle$files)
  samples <- read_tab(args[1], "samples")$sample_name
  variants <- read_tab(args[1], "variants")
  coords <- read_tab(args[1], "coordinates")
  expression <- read_tab(args[1], "expression")
  cis_window <- read_manifest(args[1], "inputs.json")$cis_window
  stopifnot(identical(expression$sample_name, samples), length(samples) == oracle$samples)
  y <- as.matrix(expression[-1L])
  rownames(y) <- samples
  bigpheno <- bigPheno(y)
  backing <- tempfile("geuvadis-interaction-")
  bk <- paste0(backing, ".bk")
  if (.Platform$endian != "little" ||
      !file.symlink(normalizePath(file.path(args[1], "dosages.f32")), bk)) {
    stop("Benchmark needs a little-endian host with symlink support")
  }
  on.exit(unlink(bk), add = TRUE)
  geno <- bigstatsr::FBM(length(samples), nrow(variants), type = "float", backingfile = backing,
                        create_bk = FALSE, is_read_only = TRUE)
  bigsnp <- list(genotypes = geno, fam = data.frame(sample.ID = samples), map = variants)
  sample_matrix <- function(directory, name) {
    x <- read_tab(directory, name)
    stopifnot(identical(x$sample_name, samples))
    out <- as.matrix(x[-1L])
    rownames(out) <- samples
    out
  }
  keys <- function(x) paste(x$pheno, x$snp, x$term, ifelse(is.na(x$exposure), "", x$exposure), sep = "\t")
  torch::torch_set_num_threads(1L)
  compare <- function(panel) {
    directory <- file.path(args[2], panel)
    design <- sample_matrix(directory, "covariates")
    exposure <- sample_matrix(directory, "exposure")
    elapsed <- system.time(scan <- marginalQTL(bigpheno, bigsnp, coords, design,
      cis_window = cis_window, do_rint = FALSE, min_snps = 1L, output_dir = NULL, engine = "torch",
      torch_args = list(mode = "interaction", device = device, exposure = exposure,
                        maf_threshold_interaction = oracle$maf_threshold_interaction)))[["elapsed"]]
    actual <- as.data.frame(scan$interaction)
    expected <- read_tab(directory, "nominal")
    k <- keys(actual)
    ref_keys <- keys(expected)
    stopifnot(!anyDuplicated(k), !anyDuplicated(ref_keys), setequal(k, ref_keys))
    expected <- expected[match(k, ref_keys), ]
    stopifnot(identical(expected$df, actual$df))
    leads <- read_tab(directory, "lead")
    stopifnot(!anyDuplicated(scan$lead$pheno), !anyDuplicated(leads$pheno), setequal(scan$lead$pheno, leads$pheno))
    actual_leads <- scan$lead$snp[match(leads$pheno, scan$lead$pheno)]
    lead_matches <- sum(actual_leads == leads$snp)
    disagreement <- lapply(which(actual_leads != leads$snp), function(i) {
      ids <- c(leads$snp[i], actual_leads[i])
      products <- expected$pheno == leads$pheno[i] & expected$term == "interaction"
      scores <- function(rows) unname(vapply(ids, function(id) max(abs(rows$t_stat[products & rows$snp == id])), numeric(1)))
      dosage <- geno[, match(ids, variants$marker.ID), drop = FALSE]
      reference_scores <- scores(expected)
      observed_scores <- scores(actual)
      tied <- function(x) abs(diff(x)) <= policy$effect_atol + policy$effect_rtol * max(x)
      identical_dosages <- identical(dosage[, 1L], dosage[, 2L])
      list(pheno = leads$pheno[i], reference_snp = ids[1], observed_snp = ids[2],
           reference_max_abs_t = reference_scores, observed_max_abs_t = observed_scores,
           identical_dosages = identical_dosages,
           equivalent = identical_dosages && tied(reference_scores) && tied(observed_scores))
    })
    # Diagnose the worst normalized errors using singular values of the
    # covariate-projected joint design in double precision.
    projection <- qr(cbind(1, design))
    gram_condition <- function(snp) {
      g <- geno[, match(snp, variants$marker.ID)]
      missing <- is.na(g) | g == -9
      g[missing] <- mean(g[!missing])
      x <- qr.resid(projection, cbind(g, exposure, exposure * g))
      singular_values <- svd(x, nu = 0L, nv = 0L)$d
      (max(singular_values) / min(singular_values))^2
    }
    stats <- c("beta", "se", "t_stat", "neg_log10_p")
    actual$neg_log10_p <- -log10(actual$pvalue)
    expected$neg_log10_p <- -log10(expected$pvalue)
    errors <- lapply(setNames(stats, stats), function(stat) {
      x <- actual[[stat]]
      y <- expected[[stat]]
      stopifnot(all(is.finite(x)), all(is.finite(y)))
      delta <- abs(x - y)
      # Use the small-fixture tolerances throughout and record any excursions.
      limit <- if (stat == "neg_log10_p") policy$log_pvalue_atol else policy$effect_atol + policy$effect_rtol * abs(y)
      worst <- which.max(delta / limit)
      list(max_absolute = max(delta), outside_tolerance = sum(delta > limit), worst_key = k[worst],
           worst_observed = x[worst], worst_reference = y[worst],
           worst_gram_condition = gram_condition(actual$snp[worst]))
    })
    equivalent <- sum(vapply(disagreement, function(x) x$equivalent, logical(1)))
    list(passed = lead_matches + equivalent == nrow(leads) &&
           all(vapply(errors, function(x) x$outside_tolerance == 0, logical(1))),
         term_rows = nrow(actual), leads_matched = lead_matches, dosage_equivalent_leads = equivalent,
         phenotypes = nrow(leads), lead_disagreements = disagreement, df = unique(actual$df),
         errors = errors, seconds = elapsed, block_variants = scan$metadata$block_variants,
         memory_retries = scan$metadata$memory_retries, host_operations = scan$metadata$host_operations)
  }
  panels <- c("continuous", "binary", "multiple")
  result <- lapply(setNames(panels, panels), compare)
  report <- list(passed = all(vapply(result, function(x) x$passed, logical(1))),
                 device = device, precision = "float32", samples = length(samples), entry_point = "marginalQTL",
                 source_commit = oracle$source_commit, reference_manifest_sha256 = sha(file.path(args[2], "manifest.json")),
                 torch_reference = oracle$torch, reference_runtime = oracle$runtime,
                 reference_regression_seconds = oracle$regression_seconds,
                 session = capture.output(sessionInfo()), torch_r = as.character(packageVersion("torch")),
                 tolerances = policy, panels = result)
  jsonlite::write_json(report, args[3], auto_unbox = TRUE, pretty = TRUE, digits = 12)
  if (!report$passed) stop("Parity discrepancies recorded in ", args[3])
}
main()
