#!/usr/bin/env Rscript
# Compare public discovery and conditional calls with a pinned Python run.
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% 3:4) {
    stop("Usage: compare_discovery.R <prepared directory> <reference directory> <new report.json> [cpu|cuda[:N]|mps]")
  }
  file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  pkgload::load_all(normalizePath(file.path(dirname(file), "../..")), quiet = TRUE)
  device <- torchqtl_device(if (length(args) == 4L) args[4L] else "cpu")
  if (file.exists(args[3L])) stop("Report already exists")
  tab <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  input <- function(name) tab(file.path(args[1L], paste0(name, ".tsv")))
  ref <- function(name) tab(file.path(args[2L], paste0(name, ".tsv")))
  ids <- input("samples")$sample_name
  variants <- input("variants")
  coords <- input("coordinates")
  covar <- input("covariates")
  expr <- input("expression")
  stopifnot(identical(ids, expr$sample_name), identical(ids, covar$sample_name))
  design <- as.matrix(covar[-1])
  rownames(design) <- ids
  backing <- tempfile("geuvadis-reference-")
  bk <- paste0(backing, ".bk")
  # Prepared dosages are little-endian float32 in FBM column order. Link them
  # read-only so the benchmark never duplicates the full dosage matrix in RAM.
  if (.Platform$endian != "little") stop("This benchmark requires a little-endian host")
  if (!file.symlink(normalizePath(file.path(args[1L], "dosages.f32")), bk)) {
    stop("Cannot link read-only dosage file into the benchmark directory")
  }
  on.exit(unlink(bk), add = TRUE)
  geno <- bigstatsr::FBM(length(ids), nrow(variants), type = "float",
                        backingfile = backing, create_bk = FALSE, is_read_only = TRUE)
  bigsnp <- list(genotypes = geno, fam = data.frame(sample.ID = ids), map = variants)
  expression <- as.matrix(expr[-1])
  rownames(expression) <- ids
  bigpheno <- bigPheno(expression)
  fixed <- ref("fixed_permutations")
  stopifnot(identical(fixed$sample_id, ids))
  orders <- as.matrix(fixed[-1])
  torch::torch_set_num_threads(1L)
  # Validate the null itself on the first eight genes before beta fitting.
  prep <- jsonlite::read_json(file.path(args[1L], "inputs.json"))
  info <- jsonlite::read_json(file.path(args[2L], "manifest.json"), simplifyVector = TRUE)
  stopifnot(identical(info$prepared_manifest_sha256,
                      digest::digest(file = file.path(args[1L], "inputs.json"), algo = "sha256")))
  input_map <- torchqtl_prepare_input(bigpheno, bigsnp, coords, design, prep$cis_window)
  source <- torchqtl_orders(length(ids), ncol(orders), fixed_permutations = orders)
  maxima <- ref("maxima")
  smoke <- seq_len(min(8L, nrow(coords)))
  null_errors <- vapply(smoke, function(i) {
    fit <- torchqtl_perm_scan(input_map, i, orders = source, block_variants = 2048L,
                              perm_batch = 128L, block_bytes = 256 * 1024^2, device = device)
    reference <- unlist(maxima[match(coords$pheno_name[i], maxima$phenotype_id), -1], use.names = FALSE)
    max(abs(fit$maxima - reference))
  }, numeric(1L))
  options <- list(n_perm = ncol(orders), fixed_permutations = orders, device = device,
                  return_nominal = FALSE, perm_batch = 128L, block_variants = 2048L,
                  block_bytes = 256 * 1024^2)
  scan <- function(options) run_conditional_qtl(
    bigpheno, bigsnp, coords, design, engine = "torch", cis_window = prep$cis_window,
    do_rint = FALSE, min_snps = 1L, output_dir = NULL, torch_args = options
  )
  discovery_seconds <- system.time(discovery <- scan(c(options, list(mode = "permutation"))))[["elapsed"]]
  independent_seconds <- system.time(out <- scan(c(options, list(
    mode = "independent", discovery = discovery$discovery
  ))))[["elapsed"]]
  d <- out$lead
  m <- ref("marginal")
  q <- ref("qvalues")
  expected <- ref("independent")
  actual <- out$independent
  stopifnot(nrow(d) == nrow(m), !anyDuplicated(d$pheno),
            setequal(d$pheno, m$phenotype_id), setequal(q$phenotype_id, m$phenotype_id))
  d <- d[match(m$phenotype_id, d$pheno), ]
  q <- q[match(m$phenotype_id, q$phenotype_id), ]
  pair <- function(g, rank, variant) paste(g, rank, variant, sep = "|")
  actual_ids <- pair(actual$pheno, actual$rank, actual$snp)
  expected_ids <- pair(expected$phenotype_id, expected$rank, expected$variant_id)
  # Two lead IDs can be statistically indistinguishable in perfect LD.
  # Keep the exact IDs and report dosage equivalence for every discrepancy.
  discrepancy <- function(genes, rank, ids_r, ids_py) {
    different <- which(is.na(ids_r) | is.na(ids_py) | ids_r != ids_py)
    if (!length(different)) return(data.frame())
    vapply_r2 <- function(k) {
      if (is.na(ids_r[k]) || is.na(ids_py[k])) return(NA_real_)
      cols <- match(c(ids_r[k], ids_py[k]), variants$marker.ID)
      if (anyNA(cols)) stop("Unknown winner variant")
      g <- geno[, cols, drop = FALSE]
      stats::cor(g[, 1L], g[, 2L])^2
    }
    data.frame(pheno = genes[different], rank = rank[different], R = ids_r[different],
               python = ids_py[different], genotype_r2 = vapply(different, vapply_r2, numeric(1L)))
  }
  ranks <- merge(actual[c("pheno", "rank", "snp")], expected[c("phenotype_id", "rank", "variant_id")],
                 by.x = c("pheno", "rank"), by.y = c("phenotype_id", "rank"), all = TRUE)
  error <- function(x, y) {
    if (!all(is.finite(x)) || !all(is.finite(y))) return(Inf)
    max(abs(x - y))
  }
  worst <- function(observed, reference) {
    finite <- which(is.finite(observed) & is.finite(reference))
    if (!length(finite)) return(NULL)
    i <- finite[which.max(abs(observed[finite] - reference[finite]))]
    list(phenotype = d$pheno[i], observed_snp = d$snp[i], reference_snp = m$variant_id[i],
         observed = observed[i], reference = reference[i])
  }
  summary <- list(reference = info, device = device, session = capture.output(sessionInfo()),
                  elapsed_seconds = discovery_seconds + independent_seconds,
                  discovery_seconds = discovery_seconds, independent_seconds = independent_seconds,
                  discovery_tiles = discovery$metadata[c("block_variants", "perm_batch", "memory_retries")],
                  independent_tiles = out$metadata[c("block_variants", "perm_batch", "memory_retries")],
                  smoke_maxima_compared = length(smoke) * ncol(orders),
                  smoke_max_absolute_r2_error = max(null_errors),
                  R = as.character(getRversion()), torch = as.character(packageVersion("torch")),
                  qvalue_version = as.character(packageVersion("qvalue")),
                  python_cutoff = info$cutoff, R_cutoff = unique(d$cutoff),
                  max_absolute_beta_log10p = error(log10(d$p_beta), log10(m$pval_beta)),
                  max_absolute_qvalue = error(d$qvalue, q$qval),
                  max_absolute_empirical = error(d$p_empirical, m$pval_perm),
                  max_absolute_nominal_log10p = error(log10(d$pvalue), log10(m$pval_nominal)),
                  worst_beta_log10p = worst(log10(d$p_beta), log10(m$pval_beta)),
                  worst_qvalue = worst(d$qvalue, q$qval),
                  worst_empirical = worst(d$p_empirical, m$pval_perm),
                  marginal_lead_disagreements = discrepancy(m$phenotype_id, rep(1L, nrow(m)), d$snp, m$variant_id),
                  independent_lead_disagreements = discrepancy(ranks$pheno, ranks$rank, ranks$snp,
                                                               ranks$variant_id),
                  discoveries_only_R = setdiff(d$pheno[d$qvalue <= .05], q$phenotype_id[q$qval <= .05]),
                  discoveries_only_python = setdiff(q$phenotype_id[q$qval <= .05], d$pheno[d$qvalue <= .05]),
                  independent_calls_R = nrow(actual), independent_calls_python = nrow(expected),
                  calls_only_R = setdiff(actual_ids, expected_ids),
                  calls_only_python = setdiff(expected_ids, actual_ids))
  summary$passed <- !length(summary$calls_only_R) && !length(summary$calls_only_python) &&
    !length(summary$discoveries_only_R) && !length(summary$discoveries_only_python) &&
    !nrow(summary$marginal_lead_disagreements) && max(null_errors) < 1e-5 &&
    summary$max_absolute_beta_log10p < 1e-3
  jsonlite::write_json(summary, args[3L], auto_unbox = TRUE, pretty = TRUE, digits = 15)
  print(summary[setdiff(names(summary), "reference")])
  if (!summary$passed) stop("Discovery comparison failed; see report: ", args[3L])
}
main()
