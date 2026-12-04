#!/usr/bin/env Rscript
# Set BLAS thread limits before starting R. Requires PLINK 2 with --glm mperm.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript benchmarks/run_plink_geuvadis.R PREPARED_DIR SOURCE_PFILE PLINK2 OUTPUT_DIR")
}
inputs <- normalizePath(args[1L], mustWork = TRUE)
pfile <- args[2L]
plink <- normalizePath(args[3L], mustWork = TRUE)
output <- args[4L]
if (!dir.create(output, recursive = TRUE)) stop("Use a new output directory")
output <- normalizePath(output)
repeats <- as.integer(Sys.getenv("BIGQTL_PLINK_REPEATS", "3"))
n_perm <- as.integer(Sys.getenv("BIGQTL_PLINK_PERMUTATIONS", "1000"))
stopifnot(repeats >= 1L, n_perm >= 2L)
seed <- 123456L

manifest <- jsonlite::read_json(file.path(inputs, "inputs.json"))
source_files <- paste0(pfile, c(".pgen", ".pvar", ".psam"))
source_hashes <- vapply(source_files, digest::digest, "", algo = "sha256", file = TRUE)
stopifnot(identical(unname(source_hashes),
                    unlist(manifest$asset_hashes[basename(source_files)], use.names = FALSE)),
          manifest$mean_imputed_dosages == 0L, .Platform$endian == "little")

read_tsv <- function(file) {
  read.delim(file, check.names = FALSE, colClasses = "character")
}
read_input <- function(name) read_tsv(file.path(inputs, paste0(name, ".tsv")))
write_tsv <- function(x, file) write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE)
psam <- read_tsv(paste0(pfile, ".psam"))
setup_seconds <- system.time({
  samples <- read_input("samples")$sample_name
  phenotype <- read_input("expression")
  covariates <- read_input("covariates")
  map <- read_input("variants")
  coords <- read_input("coordinates")
  map$physical.pos <- as.integer(map$physical.pos)
  coords$start <- as.integer(coords$start)
  coords$end <- as.integer(coords$end)
  design <- as.data.frame(lapply(covariates[-1L], as.numeric), row.names = samples)
  expr <- as.matrix(phenotype[-1L])
  storage.mode(expr) <- "double"
  stopifnot(identical(samples, psam[["#IID"]]), identical(samples, phenotype$sample_name),
            identical(samples, covariates$sample_name), identical(coords$pheno_name, colnames(expr)),
            all(is.finite(expr)), all(is.finite(as.matrix(design))),
            qr(cbind(1, design))$rank == ncol(design) + 1L)
  bigpheno <- bigQTL::bigPheno(expr, rowData = data.frame(sample_name = samples),
                              colData = data.frame(pheno_name = colnames(expr)))
  backing <- file.path(output, "genotypes")
  stopifnot(file.symlink(file.path(inputs, "dosages.f32"), paste0(backing, ".bk")))
  geno <- bigstatsr::FBM(length(samples), nrow(map), type = "float", backingfile = backing,
                        create_bk = FALSE, is_read_only = TRUE)
  bigsnp <- structure(list(genotypes = geno, fam = data.frame(sample.ID = samples),
                           map = map), class = "bigSNP")
})[["elapsed"]]
window <- manifest$cis_window
features <- coords$pheno_name
cis <- setNames(lapply(seq_len(nrow(coords)), function(i) {
  which(map$chromosome == coords$chromosome[i] &
          map$physical.pos >= coords$start[i] - window &
          map$physical.pos <= coords$end[i] + window)
}), features)

run_plink <- function(flags, prefix) {
  console <- paste0(prefix, ".console")
  status <- system2(plink, shQuote(c("--threads", "1", flags, "--out", prefix)),
                    stdout = console, stderr = console)
  if (status != 0L) stop(paste(readLines(console), collapse = "\n"))
}

panel <- file.path(output, "panel")
pheno_file <- file.path(output, "phenotypes.tsv")
covar_file <- file.path(output, "covariates.tsv")
extract <- setNames(file.path(output, paste0(features, ".snplist")), features)
plink_setup_seconds <- system.time({
  names(phenotype)[1L] <- names(covariates)[1L] <- "#IID"
  write_tsv(phenotype, pheno_file)
  write_tsv(covariates, covar_file)
  for (feature in features) writeLines(map$marker.ID[cis[[feature]]], extract[[feature]])
  panel_extract <- file.path(output, "panel.snplist")
  writeLines(map$marker.ID, panel_extract)
  run_plink(c("--pfile", pfile, "--extract", panel_extract, "--make-pgen"), panel)
})[["elapsed"]]
pvar_lines <- readLines(paste0(panel, ".pvar"))
pvar <- read.delim(text = pvar_lines[!startsWith(pvar_lines, "##")], check.names = FALSE,
                   colClasses = "character")
variant_order <- match(map$marker.ID, pvar$ID)
stopifnot(nrow(pvar) == nrow(map), !anyNA(variant_order), !anyDuplicated(variant_order),
          identical(map$allele1, pvar$ALT[variant_order]),
          identical(map$allele2, pvar$REF[variant_order]),
          identical(samples, read_tsv(paste0(panel, ".psam"))[["#IID"]]))

native <- function(mode, repetition) {
  bigQTL::fastqtl_cis(bigpheno, bigsnp, coords, design,
                     cis_window = window, mode = mode, seed = seed,
                     n_perm = n_perm, threads = 1L, do_rint = FALSE)
}
cli <- function(mode, repetition) {
  for (i in seq_along(features)) {
    feature <- features[i]
    prefix <- file.path(output, paste(mode, repetition, i, sep = "-"))
    permutation <- if (mode == "permutation") paste0("mperm=", n_perm)
    run_plink(c("--pfile", panel, "--extract", extract[[feature]],
                "--pheno", pheno_file, "--pheno-name", feature, "--covar", covar_file,
                "--seed", seed + i, "--glm", "omit-ref", "hide-covar", permutation), prefix)
  }
}

set.seed(20261204L)
timings <- list()
results <- list()
for (mode in c("nominal", "permutation")) {
  for (repetition in 0:repeats) {
    for (method in sample(c("bigQTL", "PLINK2"))) {
      message(mode, " ", method, " ", if (repetition == 0L) "warm-up" else repetition)
      invisible(gc())
      run <- if (method == "bigQTL") native else cli
      elapsed <- system.time(result <- run(mode, repetition), gcFirst = FALSE)[["elapsed"]]
      if (repetition == repeats && method == "bigQTL") results[[mode]] <- result
      if (repetition > 0L) {
        timings[[length(timings) + 1L]] <- data.frame(mode, method, repetition, elapsed)
      }
    }
  }
}

read_report <- function(feature, i, mode, suffix = "") {
  report <- file.path(output, paste0(paste(mode, repeats, i, sep = "-"),
                                     ".", feature, ".glm.linear", suffix))
  x <- read.delim(report, check.names = FALSE, na.strings = c("NA", "nan"))
  ix <- match(x$ID, map$marker.ID)
  stopifnot(setequal(ix, cis[[feature]]), length(ix) == length(cis[[feature]]),
            identical(x$A1, map$allele1[ix]), identical(x$REF, map$allele2[ix]))
  x$pheno <- feature
  x
}
bind_reports <- function(mode, suffix = "") {
  do.call(rbind, Map(function(feature, i) read_report(feature, i, mode, suffix),
                     features, seq_along(features)))
}
match_report <- function(native_rows, plink_rows) {
  native_key <- paste(native_rows$pheno, native_rows$snp)
  plink_key <- paste(plink_rows$pheno, plink_rows$ID)
  idx <- match(native_key, plink_key)
  stopifnot(!anyNA(idx), !anyDuplicated(idx), length(idx) == length(plink_key))
  plink_rows[idx, ]
}

n <- results$nominal$nominal
p <- match_report(n, bind_reports("nominal"))
pp <- match_report(n, bind_reports("permutation"))
stopifnot(all(p$OBS_CT == length(samples)), all(p$TEST == "ADD"),
          all(p$P == pp$P), all(p$BETA == pp$BETA), all(p$SE == pp$SE),
          all(is.finite(n$pvalue)), all(is.finite(p$P)), all(n$pvalue > 0), all(p$P > 0))

native_perm <- results$permutation$nominal
perm_idx <- match(paste(n$pheno, n$snp), paste(native_perm$pheno, native_perm$snp))
stopifnot(!anyNA(perm_idx), !anyDuplicated(perm_idx), length(perm_idx) == nrow(native_perm))
native_perm <- native_perm[perm_idx, ]
plink_perm <- match_report(n, bind_reports("permutation", ".mperm"))
pairs <- data.frame(feature = n$pheno, variant = n$snp,
                    p_bigQTL = n$pvalue, p_plink2 = p$P,
                    beta_bigQTL = n$beta, beta_plink2 = p$BETA,
                    se_bigQTL = n$se, se_plink2 = p$SE,
                    emp1_bigQTL = native_perm$p_perm, emp1_plink2 = plink_perm$EMP1,
                    emp2_bigQTL = native_perm$p_emp2, emp2_plink2 = plink_perm$EMP2)
log_delta <- abs(log10(pairs$p_bigQTL) - log10(pairs$p_plink2))
stopifnot(all(is.finite(as.matrix(pairs[-c(1L, 2L)]))), max(log_delta) < 1e-5,
          max(abs(pairs$beta_bigQTL - pairs$beta_plink2)) < 1e-5,
          max(abs(pairs$se_bigQTL - pairs$se_plink2)) < 1e-5,
          all(pairs$emp2_bigQTL >= pairs$emp1_bigQTL),
          all(pairs$emp2_plink2 >= pairs$emp1_plink2))

comparison <- function(rows) {
  empirical <- function(x, y) {
    delta <- abs(x - y)
    list(pearson_r = cor(x, y), mean_abs_error = mean(delta),
         p95_abs_error = unname(quantile(delta, 0.95)), max_abs_error = max(delta))
  }
  unsaturated <- pmin(rows$emp2_bigQTL, rows$emp2_plink2) < 1
  list(cis_pairs = nrow(rows),
       nominal = list(max_abs_log10_p = max(abs(log10(rows$p_bigQTL) - log10(rows$p_plink2))),
                      max_abs_beta = max(abs(rows$beta_bigQTL - rows$beta_plink2)),
                      max_abs_se = max(abs(rows$se_bigQTL - rows$se_plink2))),
       emp1 = empirical(rows$emp1_bigQTL, rows$emp1_plink2),
       emp2 = empirical(rows$emp2_bigQTL, rows$emp2_plink2),
       emp2_below_one = sum(unsaturated),
       emp2_below_one_mean_abs_error =
         mean(abs(rows$emp2_bigQTL[unsaturated] - rows$emp2_plink2[unsaturated])))
}
by_feature <- setNames(lapply(features, function(feature) {
  rows <- pairs[pairs$feature == feature, ]
  lead <- rows[which.min(rows$p_bigQTL), ]
  c(comparison(rows),
    list(lead = lead, lead_matches = lead$variant %in% rows$variant[rows$p_plink2 == min(rows$p_plink2)],
         plink2_lead_ties = sum(rows$p_plink2 == min(rows$p_plink2))))
}), features)
timings <- do.call(rbind, timings)
summary <- aggregate(elapsed ~ mode + method, timings, median)
names(summary)[names(summary) == "elapsed"] <- "median_seconds"
meta <- list(
  source_head = system("git rev-parse HEAD", intern = TRUE),
  method_order_seed = 20261204L,
  method_order = "Randomized within each mode and repeat; sequential execution",
  native_dll_sha256 = digest::digest(getLoadedDLLs()[["bigQTL"]][["path"]], algo="sha256", file=TRUE),
  plink2 = list(version = system2(plink, "--version", stdout = TRUE),
                binary_sha256 = digest::digest(plink, algo = "sha256", file = TRUE)),
  bigQTL = as.character(packageVersion("bigQTL")),
  R = R.version.string, cpu = sub("^model name[[:space:]]*:[[:space:]]*", "",
                                 grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[1L]),
  threads = 1L, repeats = repeats, permutations = n_perm, native_seed = seed,
  plink2_seeds = setNames(as.list(seed + seq_along(features)), features),
  samples = length(samples), features = length(features), variants = nrow(map),
  covariates = ncol(design), cis_window = window,
  source = manifest[c("asset_hashes", "tensorqtl_commit", "mean_imputed_dosages")],
  setup_seconds = list(bigQTL_mmap_inputs = setup_seconds, plink2_subset_and_inputs = plink_setup_seconds),
  timings = timings, timing_summary = summary,
  comparison = comparison(pairs), per_feature = by_feature
)
jsonlite::write_json(meta, file.path(output, "plink-results.json"), auto_unbox = TRUE,
                    digits = 12L, pretty = TRUE, na = "null")
con <- gzfile(file.path(output, "plink-nominal-pairs.csv.gz"), "wt")
write.csv(pairs, con, row.names = FALSE)
close(con)
print(summary)
