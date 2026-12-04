# Run from the repository root with the prepared GEUVADIS inputs.
source("R/fastqtl.R")
args <- commandArgs(trailingOnly = TRUE)
inputs <- args[[1L]]
read_input <- function(file) {
  read.delim(file.path(inputs, file), check.names = FALSE, colClasses = "character")
}
map <- read_input("variants.tsv")
positions <- as.integer(map$physical.pos)
phenotypes <- read_input("coordinates.tsv")
starts <- as.integer(phenotypes$start)
ends <- as.integer(phenotypes$end)
covariates <- read_input("covariates.tsv")
design <- as.data.frame(lapply(covariates[-1L], as.numeric), row.names = covariates$sample_name)
samples <- read_input("samples.tsv")$sample_name

measure <- function(label, f, repetitions = 5L) {
  f()
  timings <- replicate(repetitions, system.time(f())[c(1L, 2L, 3L)])
  cat(label, " (warm median seconds; ", repetitions, " runs)\n", sep = "")
  print(apply(timings, 1L, median))
}
measure("Metadata validation", function() {
  fastqtl_ids(map$marker.ID, nrow(map), "variant IDs")
  fastqtl_positions(positions, nrow(map), "variant positions")
  fastqtl_chromosomes(map$chromosome, nrow(map), "variant chromosomes")
  fastqtl_ids(phenotypes$pheno_name, nrow(phenotypes), "phenotype IDs")
  fastqtl_ids(samples, length(samples), "sample IDs")
})
measure("Design matrix and QR", function() fastqtl_design(design), 20L)
build_windows <- function() {
  fastqtl_windows(map$chromosome, positions, phenotypes$chromosome,
                  starts - 1e6, ends + 1e6)
}
measure("Cis window indexing", build_windows)

windows <- build_windows()
n_variants <- length(windows$order)
selected <- windows$first <= windows$last
depth <- cumsum(tabulate(windows$first[selected], n_variants + 1L) -
                tabulate(windows$last[selected] + 1L, n_variants + 1L))
counts <- pmax(0L, windows$last - windows$first + 1L)
batches <- fastqtl_batches(seq_len(nrow(phenotypes)), counts, 128L, 64 * 1024^2, TRUE)
print(list(
  samples = length(samples),
  phenotypes = nrow(phenotypes),
  genotyped_variants = n_variants,
  rank = ncol(fastqtl_design(design)),
  variants_in_any_window = sum(depth > 0),
  max_window_membership = max(depth),
  mean_window_membership = mean(depth[depth > 0]),
  nominal_pairs = sum(counts),
  native_calls = length(batches),
  stock_kernel_calls = sum(ceiling(counts / 4096)),
  variant_map_already_sorted = identical(windows$order, seq_len(nrow(map)))
))
