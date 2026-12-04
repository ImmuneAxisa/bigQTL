# Canonical model calls used by the benchmark harnesses and read by knitr.
# These definitions are sourced by the harnesses, never executed by the vignette.

## ---- benchmark-native ----
qtl_benchmark_native <- function(bigpheno, bigsnp, coords, design, window,
                                 mode, seed, n_perm, threads = 1L,
                                 output_dir = NULL, batch_size = 128L) {
  # NULL returns all SNP rows plus the lead table in memory. A directory
  # streams SNP rows to Parquet and returns a lazy Arrow Dataset.
  bigQTL::fastqtl_cis(
    bigpheno, bigsnp, coords, design,
    cis_window = window, mode = mode, seed = seed, n_perm = n_perm,
    threads = threads, do_rint = FALSE, output_dir = output_dir,
    batch_size = batch_size
  )
}

## ---- benchmark-fastqtl ----
qtl_benchmark_fastqtl_flags <- function(inputs, output, window, mode, seed, n_perm) {
  inference <- if (mode == "nominal") c("--threshold", "1") else c("--permute", n_perm)
  c("--vcf", file.path(inputs, "reference.vcf.gz"),
    "--bed", file.path(inputs, "reference.bed.gz"),
    "--cov", file.path(inputs, "reference.covariates.txt"),
    "--region", "chr18", "--window", window, "--seed", seed,
    inference, "--out", file.path(output, "results.tsv"),
    "--log", file.path(output, "fastqtl.log"), "--silent")
}

## ---- benchmark-plink ----
qtl_benchmark_plink_flags <- function(panel, cis_snplist, phenotypes, feature,
                                     covariates, mode, seed, n_perm) {
  # Called once per feature: the permutation maximum is over this cis list.
  inference <- if (mode == "permutation") paste0("mperm=", n_perm)
  c("--pfile", panel, "--extract", cis_snplist,
    "--pheno", phenotypes, "--pheno-name", feature,
    "--covar", covariates, "--seed", seed,
    "--glm", "omit-ref", "hide-covar", inference)
}
