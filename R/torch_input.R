# Allele summaries adapted from tensorQTL v1.0.10 core.py.
# Copyright and BSD-3-Clause terms are in inst/licenses/tensorqtl-BSD-3-Clause.txt.
# Internal host adapter for the torch engine. Matrices crossing this boundary
# have G[variant, sample], Y[phenotype, sample], and C[sample, covariate].
# Keep the raw design here so the kernel owns centering and residualization.
torchqtl_prepare_input <- function(bigpheno, bigsnp, pheno_coord, design = NULL,
                                   cis_window = 1e6, paired_covariates = NULL) {
  fastqtl_scalar(cis_window, "cis_window", 0)
  geno <- bigsnp$genotypes
  pheno <- bigpheno$pheno
  if (!inherits(geno, "FBM") || !inherits(pheno, "FBM")) {
    stop("bigsnp$genotypes and bigpheno$pheno must be FBMs", call. = FALSE)
  }
  g_ids <- fastqtl_ids(bigsnp$fam$sample.ID, nrow(geno), "genotype sample IDs")
  p_ids <- fastqtl_ids(bigpheno$rowData$sample_name, nrow(pheno), "phenotype sample IDs")
  p_names <- fastqtl_ids(bigpheno$colData$pheno_name, ncol(pheno), "phenotype column IDs")
  map <- bigsnp$map
  snp_ids <- fastqtl_ids(map$marker.ID, ncol(geno), "variant IDs")
  if (is.null(design)) {
    ids <- intersect(p_ids, g_ids)
    design <- data.frame(row.names = ids)
  } else {
    if (!is.data.frame(design) && !is.matrix(design)) {
      stop("design must be a data frame or numeric matrix", call. = FALSE)
    }
    if (is.data.frame(design) && .row_names_info(design, 1L) < 0L) {
      stop("design needs explicit sample IDs as row names", call. = FALSE)
    }
    ids <- fastqtl_ids(rownames(design), nrow(design), "design sample IDs")
  }
  g_rows <- fastqtl_match(ids, g_ids, "genotype samples")
  p_rows <- fastqtl_match(ids, p_ids, "phenotype samples")
  if (length(ids) < 3L) stop("at least three aligned samples are required", call. = FALSE)
  covariates <- torchqtl_input_design(design)
  if (nrow(covariates) <= ncol(covariates) + 2L) {
    stop("covariates leave no residual degrees of freedom for association", call. = FALSE)
  }
  if (!is.data.frame(pheno_coord) ||
      !all(c("pheno_name", "chromosome", "start", "end") %in% names(pheno_coord))) {
    stop("pheno_coord must contain pheno_name, chromosome, start and end", call. = FALSE)
  }
  phenos <- fastqtl_ids(pheno_coord$pheno_name, nrow(pheno_coord), "coordinate phenotype IDs")
  p_cols <- fastqtl_match(phenos, p_names, "phenotype columns")
  paired <- NULL
  if (!is.null(paired_covariates)) {
    if (!inherits(paired_covariates, "bigPheno") || !inherits(paired_covariates$pheno, "FBM"))
      stop("paired_covariates must be a bigPheno object backed by an FBM", call. = FALSE)
    fbm <- paired_covariates$pheno
    sample_ids <- fastqtl_ids(paired_covariates$rowData$sample_name, nrow(fbm),
                              "paired covariate sample IDs")
    phenotype_ids <- fastqtl_ids(paired_covariates$colData$pheno_name, ncol(fbm),
                                 "paired covariate phenotype IDs")
    fastqtl_match(phenotype_ids, p_names, "phenotype columns")
    columns <- match(phenos, phenotype_ids)
    if (any(!is.na(columns)) && nrow(covariates) <= ncol(covariates) + 3L)
      stop("paired covariates leave no residual degrees of freedom for association", call. = FALSE)
    paired <- list(fbm = fbm, rows = fastqtl_match(ids, sample_ids, "paired covariate samples"),
                   columns = columns, phenotypes = phenos[!is.na(columns)])
  }
  starts <- fastqtl_positions(pheno_coord$start, length(phenos), "phenotype start")
  ends <- fastqtl_positions(pheno_coord$end, length(phenos), "phenotype end")
  if (any(starts > ends)) stop("phenotype start must be at or before end", call. = FALSE)
  positions <- fastqtl_positions(map$physical.pos, ncol(geno), "variant positions")
  g_chr <- fastqtl_chromosomes(map$chromosome, ncol(geno), "variant chromosomes")
  p_chr <- fastqtl_chromosomes(pheno_coord$chromosome, length(phenos), "phenotype chromosomes")
  windows <- fastqtl_windows(g_chr, positions, p_chr, starts - cis_window, ends + cis_window)
  structure(list(
    geno = geno, pheno = pheno, sample_ids = ids, g_rows = g_rows, p_rows = p_rows,
    phenotype_ids = phenos, phenotype_columns = p_cols, variant_ids = snp_ids,
    positions = positions, chromosomes = p_chr, C = covariates, paired = paired, windows = windows
  ), class = "torchqtl_input")
}

# Decode only the adjustment vector for the current phenotype.
torchqtl_phenotype_design <- function(input, i) {
  paired <- input$paired
  if (is.null(paired) || is.na(paired$columns[i])) return(input$C)
  values <- paired$fbm[paired$rows, paired$columns[i]]
  if (any(!is.finite(values)))
    stop("Nonfinite paired covariate for phenotype ", input$phenotype_ids[i], call. = FALSE)
  cbind(input$C, paired_covariate = values)
}

# Detect exact aliases in paired fits before the device normalizes residuals.
# A paired column can itself be a cis dosage, including one in the scan window.
torchqtl_paired_qr <- function(input, i, C) {
  if (is.null(input$paired) || is.na(input$paired$columns[i])) return(NULL)
  centered <- sweep(C, 2L, colMeans(C), "-")
  norms <- sqrt(colSums(centered^2))
  norms[norms == 0] <- 1
  design <- cbind(1, sweep(centered, 2L, norms, "/"))
  qr(design, tol = 1e-10)
}

torchqtl_paired_estimable <- function(rows, paired_qr) {
  centered <- t(rows - rowMeans(rows))
  residual <- qr.resid(paired_qr, centered)
  colSums(residual^2) > 1e-20 * colSums(centered^2)
}

torchqtl_input_design <- function(design) {
  design <- as.data.frame(design)
  if (anyNA(design)) stop("design must have complete covariates", call. = FALSE)
  nonfinite <- vapply(design, function(x) is.numeric(x) && any(!is.finite(x)), logical(1L))
  if (any(nonfinite)) stop("design must have finite numeric covariates", call. = FALSE)
  # Constants are represented by centering in the kernel. A one-level factor
  # must be removed before model.matrix attempts to construct its contrasts.
  constant <- vapply(design, function(x) length(unique(x)) <= 1L, logical(1L))
  predictors <- design[, !constant, drop = FALSE]
  if (!ncol(predictors)) {
    return(matrix(numeric(), nrow = nrow(design), ncol = 0L,
                  dimnames = list(rownames(design), character())))
  }
  expanded <- stats::model.matrix(~ ., data = predictors, na.action = stats::na.fail)
  expanded <- expanded[, colnames(expanded) != "(Intercept)", drop = FALSE]
  if (nrow(expanded) != nrow(design) || any(!is.finite(expanded))) {
    stop("design must yield a complete finite numeric model matrix", call. = FALSE)
  }
  expanded
}

# Indexing uses the existing chromosome/position search. Restore the input
# variant order within each window to make first-maximum tie handling stable.
torchqtl_window_indices <- function(input, phenotype_index) {
  fastqtl_scalar(phenotype_index, "phenotype_index", 1,
                 maximum = length(input$phenotype_ids), integer = TRUE)
  first <- input$windows$first[phenotype_index]
  last <- input$windows$last[phenotype_index]
  if (last < first) return(integer())
  sort(input$windows$order[seq.int(first, last)])
}

# block_bytes bounds genotype scratch, including decoded doubles, transpose,
# imputation masks and allele summaries. Metadata, C and one phenotype vector
# remain resident and are excluded from this host tile budget.
# Imputation and allele summaries here are host-double diagnostics. Observed
# entries are preserved exactly, and missing_mask lets the scan restore missing
# entries and redo imputation/counts after casting to its inference dtype.
# For float32 inference request maf_threshold = 0 here and apply the MAF gate
# after target-dtype imputation. A host MAF gate cannot recover discarded rows.
torchqtl_read_tile <- function(input, phenotype_index, offset = 1L,
                              block_variants = 128L, block_bytes = 64 * 1024^2,
                              maf_threshold = 0, missing = -9,
                              candidates = torchqtl_window_indices(input, phenotype_index)) {
  if (!inherits(input, "torchqtl_input")) stop("input must be a torchqtl_input", call. = FALSE)
  fastqtl_scalar(offset, "offset", 1, integer = TRUE)
  fastqtl_scalar(block_variants, "block_variants", 1, integer = TRUE)
  fastqtl_scalar(block_bytes, "block_bytes", 1)
  fastqtl_scalar(maf_threshold, "maf_threshold", 0, maximum = 0.5)
  if (!is.numeric(missing) || length(missing) != 1L || !is.finite(missing)) {
    stop("missing must be a finite numeric sentinel", call. = FALSE)
  }
  n <- length(input$sample_ids)
  limit <- floor(block_bytes / (64 * n))
  if (limit < 1L) stop("block_bytes cannot hold one genotype variant", call. = FALSE)
  last <- min(length(candidates), offset + min(block_variants, limit) - 1)
  columns <- if (last < offset) integer() else candidates[seq.int(offset, last)]
  G <- if (length(columns)) t(input$geno[input$g_rows, columns, drop = FALSE]) else
    matrix(numeric(), nrow = 0L, ncol = n)
  dimnames(G) <- list(input$variant_ids[columns], input$sample_ids)
  Y <- t(input$pheno[input$p_rows, input$phenotype_columns[phenotype_index], drop = FALSE])
  dimnames(Y) <- list(input$phenotype_ids[phenotype_index], input$sample_ids)
  if (any(!is.finite(Y))) {
    stop("nonfinite phenotype values for ", input$phenotype_ids[phenotype_index], call. = FALSE)
  }
  if (any(is.infinite(G))) stop("genotype dosages must be finite or missing", call. = FALSE)
  absent <- is.na(G) | G == missing
  if (any((G < 0 | G > 2) & !absent, na.rm = TRUE)) {
    stop("genotype dosages must lie between 0 and 2", call. = FALSE)
  }
  observed <- rowSums(!absent)
  all_missing <- observed == 0L
  excluded <- data.frame(variant_index = columns[all_missing],
                         snp = input$variant_ids[columns[all_missing]],
                         reason = rep("all_missing", sum(all_missing)), stringsAsFactors = FALSE)
  if (any(all_missing)) {
    G <- G[!all_missing, , drop = FALSE]
    absent <- absent[!all_missing, , drop = FALSE]
    columns <- columns[!all_missing]
    observed <- observed[!all_missing]
  }
  G[absent] <- 0
  means <- rowSums(G) / observed
  if (any(absent)) G[absent] <- means[row(G)[absent]]
  allele <- torchqtl_allele_stats(G)
  keep <- pmin(allele$af, 1 - allele$af) >= maf_threshold
  if (any(!keep)) {
    excluded <- rbind(excluded, data.frame(
      variant_index = columns[!keep], snp = input$variant_ids[columns[!keep]],
      reason = "maf", stringsAsFactors = FALSE
    ))
  }
  list(G = G[keep, , drop = FALSE], Y = Y, C = input$C,
       missing_mask = absent[keep, , drop = FALSE], imputation_precision = "float64",
       variant_indices = columns[keep], allele_stats = allele[keep, , drop = FALSE],
       excluded = excluded, n_candidates = length(candidates),
       next_offset = as.integer(last + 1), done = last >= length(candidates))
}

# Follow tensorQTL core.get_allele_stats operations in host double precision,
# including strict carrier thresholds and integer truncation before converting
# the count when AF exceeds one half. Inference uses target-dtype summaries.
torchqtl_allele_stats <- function(G) {
  n2 <- 2 * ncol(G)
  af <- rowSums(G) / n2
  alt_minor <- af <= 0.5
  upper <- G > 0.5
  alt_count <- as.integer(rowSums(G * upper))
  data.frame(af = af,
             ma_samples = as.integer(ifelse(alt_minor, rowSums(upper), rowSums(G < 1.5))),
             ma_count = as.integer(ifelse(alt_minor, alt_count, n2 - alt_count)),
             row.names = rownames(G))
}
