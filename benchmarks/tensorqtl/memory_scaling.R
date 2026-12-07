#!/usr/bin/env Rscript
# Run each workload in a fresh process (see the benchmark README).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: memory_scaling.R DEVICE N_VARIANTS N_PERM")
device <- args[1L]
variants <- as.integer(args[2L])
permutations <- as.integer(args[3L])
stopifnot(is.finite(variants), variants > 0L, is.finite(permutations), permutations > 1L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
pkgload::load_all(normalizePath(file.path(dirname(script), "../..")), quiet = TRUE)
torch::torch_set_num_threads(1L)
set.seed(1731)
samples <- 256L
ids <- paste0("s", seq_len(samples))
geno <- bigstatsr::FBM(samples, variants, type = "float")
for (start in seq.int(1L, variants, by = 64L)) {
  columns <- seq.int(start, min(start + 63L, variants))
  geno[, columns] <- matrix(rbinom(samples * length(columns), 2L, 0.3), nrow = samples)
}
map <- data.frame(marker.ID = paste0("v", seq_len(variants)), chromosome = "1",
                  physical.pos = seq_len(variants))
snp <- list(genotypes = geno, fam = data.frame(sample.ID = ids), map = map)
genes <- paste0("gene", 1:4)
pheno <- bigPheno(matrix(rnorm(samples * length(genes)), nrow = samples, dimnames = list(ids, genes)))
coords <- data.frame(pheno_name = genes, chromosome = "1", start = 1L, end = variants)
design <- matrix(rnorm(samples), ncol = 1L, dimnames = list(ids, "covariate"))
budget <- 4 * 1024^2
result <- run_conditional_qtl(pheno, snp, coords, design, engine = "torch", cis_window = 0,
  output_dir = NULL, torch_args = list(mode = "permutation", device = device, lambda = 0,
    n_perm = permutations, block_bytes = budget, block_variants = 2048L, perm_batch = 256L,
    return_nominal = FALSE))
stopifnot(result$lead$n_tested == variants, is.finite(result$lead$p_empirical))
cat(jsonlite::toJSON(list(device = result$metadata$device, variants = variants,
    permutations = permutations, block_bytes = budget, memory_retries = result$metadata$memory_retries,
    block_variants = result$metadata$block_variants, perm_batch = result$metadata$perm_batch,
    n_tested = result$lead$n_tested), auto_unbox = TRUE), "\n")
