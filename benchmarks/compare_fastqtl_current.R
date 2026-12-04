#!/usr/bin/env Rscript
# Validate the installed native engine against the pinned FastQTL nominal CLI.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: compare_fastqtl_current.R PREPARED_DIR FASTQTL_BIN NEW_OUTPUT_DIR")
inputs <- normalizePath(args[1L], mustWork = TRUE)
cli <- normalizePath(args[2L], mustWork = TRUE)
output <- args[3L]
if (!dir.create(output, recursive = TRUE)) stop("Use a new output directory")
read_input <- function(file) read.delim(file.path(inputs, file), check.names = FALSE)
manifest <- jsonlite::read_json(file.path(inputs, "inputs.json"))
samples <- read_input("samples.tsv")$sample_name
expression <- read_input("expression.tsv")
covariates <- read_input("covariates.tsv")
map <- read_input("variants.tsv")
coords <- read_input("coordinates.tsv")
expr <- as.matrix(expression[-1L])
storage.mode(expr) <- "double"
design <- as.data.frame(covariates[-1L], row.names = samples)
stopifnot(identical(samples, expression$sample_name), identical(samples, covariates$sample_name),
          identical(coords$pheno_name, colnames(expr)))
pheno <- bigQTL::bigPheno(expr, rowData = data.frame(sample_name = samples),
                          colData = data.frame(pheno_name = colnames(expr)))
backing <- file.path(output, "genotypes")
stopifnot(file.symlink(file.path(inputs, "dosages.f32"), paste0(backing, ".bk")))
geno <- bigstatsr::FBM(length(samples), nrow(map), type = "float", backingfile = backing,
                       create_bk = FALSE, is_read_only = TRUE)
bigsnp <- list(genotypes = geno, fam = data.frame(sample.ID = samples), map = map)
native <- bigQTL::fastqtl_cis(pheno, bigsnp, coords, design, cis_window = manifest$cis_window,
                             mode = "nominal", do_rint = FALSE, min_snps = 1L, threads = 1L)
reference <- file.path(output, "fastqtl.nominal.tsv")
flags <- c("--vcf", file.path(inputs, "reference.vcf.gz"), "--bed", file.path(inputs, "reference.bed.gz"),
           "--cov", file.path(inputs, "reference.covariates.txt"), "--region", "chr18",
           "--window", as.character(manifest$cis_window), "--threshold", "1", "--seed", "123456",
           "--out", reference, "--log", file.path(output, "fastqtl.log"), "--silent")
status <- system2(cli, shQuote(flags), stdout = file.path(output, "console.log"), stderr = file.path(output, "console.log"))
if (status != 0L) stop("FastQTL failed; inspect console.log")
fq <- read.table(reference, col.names = c("pheno", "snp", "distance", "ma_samples", "ma_count", "maf", "p", "beta", "se"))
n <- native$nominal
key <- function(x) paste(x$pheno, x$snp, sep = ":")
idx <- match(key(n), key(fq))
stopifnot(nrow(n) == nrow(fq), !anyNA(idx), !anyDuplicated(idx))
fq <- fq[idx, ]
pairs <- data.frame(pheno = n$pheno, snp = n$snp, native_p = n$pvalue, fastqtl_p = fq$p,
                    native_beta = n$beta, fastqtl_beta = fq$beta, native_se = n$se, fastqtl_se = fq$se)
stopifnot(all(is.finite(as.matrix(pairs[-c(1L, 2L)]))), all(pairs$native_p > 0), all(pairs$fastqtl_p > 0))
summary <- function(rows) list(pairs = nrow(rows),
  max_abs_log10_p = max(abs(log10(rows$native_p) - log10(rows$fastqtl_p))),
  max_abs_beta = max(abs(rows$native_beta - rows$fastqtl_beta)),
  max_abs_se = max(abs(rows$native_se - rows$fastqtl_se)))
per_feature <- lapply(split(pairs, pairs$pheno), function(rows) {
  lead <- rows[which.min(rows$native_p), ]
  c(summary(rows), list(native_lead = lead$snp,
                       lead_matches = lead$snp %in% rows$snp[rows$fastqtl_p == min(rows$fastqtl_p)]))
})
metrics <- summary(pairs)
stopifnot(metrics$max_abs_log10_p < 1e-5, metrics$max_abs_beta < 1e-5,
          metrics$max_abs_se < 1e-5, all(vapply(per_feature, `[[`, logical(1), "lead_matches")))
record <- list(kind = "current-build nominal validation; no timing claim", source_head = system("git rev-parse HEAD", intern = TRUE),
               cli = list(path = cli, sha256 = digest::digest(cli, algo = "sha256", file = TRUE)),
               native_library = getLoadedDLLs()[["bigQTL"]][["path"]],
               native_dll_sha256 = digest::digest(getLoadedDLLs()[["bigQTL"]][["path"]], algo="sha256", file=TRUE),
               R = R.version.string, samples = length(samples), covariates = ncol(design),
               inputs = manifest, comparison = metrics, per_feature = per_feature)
jsonlite::write_json(record, file.path(output, "fastqtl-current-nominal.json"), pretty=TRUE, auto_unbox=TRUE, digits=15)
con <- gzfile(file.path(output, "fastqtl-current-nominal-pairs.csv.gz"), "wt")
write.csv(pairs, con, row.names=FALSE)
close(con)
print(metrics)
