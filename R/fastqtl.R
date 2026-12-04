#' Map cis QTLs directly on file-backed matrices
#'
#' @param bigpheno,bigsnp Phenotype and genotype objects with FBMs and metadata.
#'   Supply finite phenotype values and genotype dosages. For an
#'   `FBM.code256` with standard hard-call coding, use
#'   `bigsnp$genotypes <- bigsnpr::snp_fastImputeSimple(bigsnp$genotypes, method = "mean2")`
#'   before scanning to fill missing genotypes with per-variant means rounded
#'   to two decimal places. For other encodings, supply pre-imputed dosages.
#' @param pheno_coord Data frame with unique `pheno_name`, `chromosome`,
#'   `start` and `end` columns on the same assembly and coordinate system
#'   as `bigsnp$map$physical.pos`.
#' @param design Optional numeric matrix or covariate data frame whose row
#'   names identify samples in both FBMs. The design determines sample order.
#'   With no design, use the shared samples in phenotype FBM order.
#' @param cis_window Non-negative padding in bases on either side of the
#'   inclusive interval. Use zero to test just the supplied interval.
#' @param mode Nominal regression or fixed-count permutation discovery.
#' @param seed Non-negative integer seed. Streams are keyed by phenotype
#'   identifier and round, independent of thread and batch scheduling.
#' @param n_perm Number of permutations per phenotype.
#' @param threads Maximum number of native workers.
#' @param block_bytes Native scratch budget in bytes.
#' @param do_rint Apply a Blom rank inverse normal transformation.
#' @param min_snps Minimum number of variants in the cis interval.
#' @param conditional_rounds Number of successive phenotype-residualization
#'   rounds after initial permutation discovery.
#' @param q_threshold Each round advances phenotypes with Storey q-values at
#'   or below this threshold. Each round has its own discovery family.
#' @param output_dir Optional directory for streamed Parquet output. Each run
#'   writes to its `fastqtl` subdirectory, which must be empty or absent.
#' @param fixed_permutations Optional integer matrix with one permutation of
#'   the aligned sample row indices in each column, for reference comparisons.
#'   If `n_perm` is omitted, use the number of columns.
#' @param n_pheno_pcs,n_geno_pcs Number of automatically computed PCs to add.
#' @param exclude_pheno_names Phenotypes excluded from optional phenotype PCA.
#' @param return_nominal Return per-variant rows. Defaults to TRUE for both
#'   modes. The lead summary is always returned.
#' @param batch_size Maximum number of phenotypes in a native call.
#' @param output_rows Maximum SNP rows per native output chunk and Parquet file.
#'   This bounds the output buffer, not total process memory or per-locus scratch.
#' @param verbose Report progress.
#'
#' @return A list with `nominal`, `lead`, and `metadata`. The lead table
#'   includes one row per scanned phenotype and round, with scan and beta-fit
#'   status, cis and tested counts, nominal and adjusted p-values, and the
#'   cumulative conditioning variant IDs. In permutation mode, `nominal`
#'   also includes `cor`, the residual Pearson correlation, `p_perm`, the
#'   pointwise empirical permutation p-value (EMP1), `p_emp2`, the empirical
#'   permutation p-value using the maximum absolute correlation across the cis
#'   variants (EMP2), and `p_beta`, the fitted FastQTL locus-wide beta CDF
#'   evaluated at the variant's effective-df p-value. `lead$p_empirical` and
#'   `lead$p_beta` summarize the locus-wide discovery test.
#'   With `output_dir`, per-variant batches are written to Parquet and returned
#'   as an Arrow dataset when there are rows. The lead summary is also written
#'   to `lead.parquet`. Effects are per unit of the
#'   dosage stored in the FBM. The map's `allele1` and `allele2` columns,
#'   where available, are retained as supplied. Covariates are expanded and
#'   rank-reduced with an intercept. Conditional rounds regress the current phenotype on each
#'   successive selected dosage, exclude selected variants, and rerun
#'   discovery on the preceding round's significant phenotypes.
#' @export
fastqtl_cis <- function(bigpheno, bigsnp, pheno_coord, design = NULL,
                        cis_window = 1e6, mode = c("nominal", "permutation"),
                        seed = 1L, n_perm = 1000L, threads = 1L,
                        block_bytes = 64 * 1024^2, do_rint = FALSE,
                        min_snps = 1L, conditional_rounds = 0L,
                        q_threshold = 0.05, output_dir = NULL,
                        fixed_permutations = NULL, n_pheno_pcs = 0L,
                        n_geno_pcs = 0L, exclude_pheno_names = NULL,
                        return_nominal = TRUE,
                        batch_size = 128L,
                        verbose = FALSE, output_rows = 1000000L) {
  mode <- match.arg(mode, c("nominal", "permutation"))
  if (!is.null(fixed_permutations) && missing(n_perm)) n_perm <- ncol(fixed_permutations)

  fastqtl_scalar(cis_window, "cis_window", 0)
  fastqtl_scalar(seed, "seed", 0, integer = TRUE)
  fastqtl_scalar(n_perm, "n_perm", if (mode == "permutation") 1 else 0, integer = TRUE)
  fastqtl_scalar(threads, "threads", 1, integer = TRUE)
  fastqtl_scalar(block_bytes, "block_bytes", 1)
  fastqtl_scalar(min_snps, "min_snps", 1, integer = TRUE)
  fastqtl_scalar(conditional_rounds, "conditional_rounds", 0, integer = TRUE)
  fastqtl_scalar(q_threshold, "q_threshold", 0, maximum = 1)
  fastqtl_scalar(n_pheno_pcs, "n_pheno_pcs", 0, integer = TRUE)
  fastqtl_scalar(n_geno_pcs, "n_geno_pcs", 0, integer = TRUE)
  fastqtl_scalar(batch_size, "batch_size", 1, integer = TRUE)
  fastqtl_scalar(output_rows, "output_rows", 1, integer = TRUE)
  if (!is.logical(do_rint) || length(do_rint) != 1L || is.na(do_rint)) {
    stop("do_rint must be TRUE or FALSE")
  }
  if (!is.logical(return_nominal) || length(return_nominal) != 1L || is.na(return_nominal)) {
    stop("return_nominal must be TRUE or FALSE")
  }
  if (mode == "nominal" && conditional_rounds > 0) {
    stop("conditional_rounds requires permutation mode")
  }
  if (mode == "nominal") n_perm <- 0L

  geno <- bigsnp$genotypes
  pheno <- bigpheno$pheno
  if (!inherits(geno, "FBM") || !inherits(pheno, "FBM")) {
    stop("bigsnp$genotypes and bigpheno$pheno must be FBMs")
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
      stop("design must be a data frame or numeric matrix")
    }
    if (is.data.frame(design) && .row_names_info(design, 1L) < 0L) {
      stop("design needs explicit sample IDs as row names")
    }
    ids <- fastqtl_ids(rownames(design), nrow(design), "design sample IDs")
  }
  g_rows <- fastqtl_match(ids, g_ids, "genotype samples")
  p_rows <- fastqtl_match(ids, p_ids, "phenotype samples")
  if (length(ids) < 3L) stop("at least three aligned samples are required")

  if (n_pheno_pcs > 0L) {
    phenotype_pcs <- compute_pheno_pcs(bigpheno, ids, n_pcs = n_pheno_pcs,
                                      exclude_pheno_names = exclude_pheno_names,
                                      ncores = threads)
    design <- cbind(design, phenotype_pcs[ids, , drop = FALSE])
  }
  if (n_geno_pcs > 0L) {
    genotype_pcs <- compute_geno_pcs(bigsnp, ids, n_pcs = n_geno_pcs, ncores = threads)
    design <- cbind(design, genotype_pcs[ids, , drop = FALSE])
  }
  basis <- fastqtl_design(design)
  if (nrow(basis) <= ncol(basis) + 1L) {
    stop("covariate rank leaves no residual degrees of freedom for association")
  }
  if (!is.null(fixed_permutations)) {
    valid <- is.matrix(fixed_permutations) && is.numeric(fixed_permutations) &&
      identical(dim(fixed_permutations), c(length(ids), as.integer(n_perm))) &&
      all(apply(fixed_permutations, 2L, function(index) {
        identical(sort(index), seq_along(ids)) || identical(sort(index), as.double(seq_along(ids)))
      }))
    if (mode != "permutation" || !valid) {
      stop("fixed_permutations must have one permutation of the aligned sample indices per column")
    }
    storage.mode(fixed_permutations) <- "integer"
  }

  if (!is.data.frame(pheno_coord) ||
      !all(c("pheno_name", "chromosome", "start", "end") %in% names(pheno_coord))) {
    stop("pheno_coord must contain pheno_name, chromosome, start and end")
  }
  phenos <- fastqtl_ids(pheno_coord$pheno_name, nrow(pheno_coord), "coordinate phenotype IDs")
  p_cols <- fastqtl_match(phenos, p_names, "phenotype columns")
  starts <- fastqtl_positions(pheno_coord$start, length(phenos), "phenotype start")
  ends <- fastqtl_positions(pheno_coord$end, length(phenos), "phenotype end")
  if (any(starts > ends)) stop("phenotype start must be at or before end")
  g_pos <- fastqtl_positions(map$physical.pos, ncol(geno), "variant positions")
  g_chr <- fastqtl_chromosomes(map$chromosome, ncol(geno), "variant chromosomes")
  p_chr <- fastqtl_chromosomes(pheno_coord$chromosome, length(phenos), "phenotype chromosomes")
  windows <- fastqtl_windows(g_chr, g_pos, p_chr, starts - cis_window, ends + cis_window)
  ordered_positions <- g_pos[windows$order]
  candidate_counts <- windows$last - windows$first + 1L
  short <- candidate_counts > 0L & candidate_counts < min_snps
  windows$last[short] <- windows$first[short] - 1L

  metadata <- list(
    regression_engine = "bigstatsr::univLinReg5",
    regression_engine_version = as.character(utils::packageVersion("bigstatsr")),
    mode = mode, phenotype_transform = if (do_rint) "Blom RINT" else "as supplied",
    coordinate_convention = "inclusive start/end and inclusive cis padding on supplied assembly",
    effect_units = "phenotype units per unit of stored genotype dosage",
    sample_ids = ids, n_samples = length(ids), covariate_rank = ncol(basis),
    n_pheno_pcs = n_pheno_pcs, n_geno_pcs = n_geno_pcs,
    cis_window = cis_window, min_snps = min_snps, seed = seed, n_perm = n_perm,
    fixed_permutations = !is.null(fixed_permutations),
    conditional_rounds = conditional_rounds, q_threshold = q_threshold,
    return_nominal = return_nominal, batch_size = batch_size, block_bytes = block_bytes,
    output_rows = output_rows, output_interface = "Arrow C Data",
    package_version = as.character(utils::packageVersion("bigQTL"))
  )
  permutation <- mode == "permutation"
  nominal_template <- fastqtl_nominal_template(permutation)
  lead_template <- fastqtl_lead(character(), character(), integer(), integer(), n_perm = n_perm)
  output <- if (!is.null(output_dir)) fastqtl_output_open(output_dir)
  nominal_parts <- list()
  lead_rounds <- list()
  output_snp_ids <- enc2utf8(snp_ids)
  output_pheno_ids <- enc2utf8(phenos)
  output_chromosomes <- enc2utf8(p_chr)
  conditioning <- rep(list(integer()), length(phenos))
  active <- seq_along(phenos)
  for (round in seq.int(0L, conditional_rounds)) {
    if (length(active) == 0L) break
    lead_parts <- list()
    batches <- if (is.null(output)) {
      fastqtl_batches(active, candidate_counts, batch_size, block_bytes, FALSE)
    } else {
      by_chromosome <- split(active, factor(p_chr[active], levels = unique(p_chr[active])))
      unlist(lapply(by_chromosome, function(index) {
        fastqtl_batches(index, candidate_counts, batch_size, block_bytes, FALSE)
      }), recursive = FALSE, use.names = FALSE)
    }
    for (batch in seq_along(batches)) {
      index <- batches[[batch]]
      seeds <- vapply(phenos[index], fastqtl_seed, integer(1L), seed = seed, round = round)
      if (verbose) message("FastQTL round ", round, ", batch ", batch, "/", length(batches))
      sink <- if (!is.null(output)) {
        chromosome <- p_chr[index[1L]]
        function(batch) {
          imported <- fastqtl_import_batch(batch)
          fastqtl_output_write_batch(output, chromosome, round, imported)
          rm(imported)
          # Native buffers are not charged to R's vector heap. Collect the
          # finished Arrow wrappers before producing the next output chunk.
          gc(verbose = FALSE)
          invisible(NULL)
        }
      } else NULL
      result <- .Call(
        "bigqtl_scan", geno, pheno, g_rows, p_rows, windows$order,
        windows$first[index], windows$last[index], p_cols[index], basis, seeds,
        fixed_permutations, as.integer(n_perm), as.integer(threads), as.double(block_bytes),
        do_rint, conditioning[index], ordered_positions,
        cbind(start = starts[index], end = ends[index]), return_nominal,
        list(phenotype_ids = output_pheno_ids[index], snp_ids = output_snp_ids,
             chromosomes = output_chromosomes[index], round = as.integer(round),
             max_rows = as.integer(output_rows), sink = sink),
        PACKAGE = "bigQTL"
      )
      leads <- lapply(seq_along(index), function(j) {
        i <- index[j]
        fit <- result$leads[[j]]
        fastqtl_lead(phenos[i], p_chr[i], round, seeds[j], fit, snp_ids, map,
                     candidate_counts[i] - length(conditioning[[i]]),
                     snp_ids[conditioning[[i]]],
                     if (short[i]) "insufficient_cis" else fit$status,
                     n_perm)
      })
      lead_parts[[batch]] <- do.call(rbind, leads)
      if (return_nominal && is.null(output) && length(result$batches)) {
        nominal_parts <- c(nominal_parts, lapply(result$batches, fastqtl_import_batch))
      }
    }
    lead <- do.call(rbind, lead_parts)
    lead <- lead[match(phenos[active], lead$pheno), , drop = FALSE]
    rownames(lead) <- NULL
    lead$qvalue <- fastqtl_qvalues(lead$p_beta)
    lead_rounds[[length(lead_rounds) + 1L]] <- lead
    keep <- which(!is.na(lead$qvalue) & lead$qvalue <= q_threshold & !is.na(lead$variant_index))
    active <- active[keep]
    for (j in seq_along(active)) {
      i <- active[j]
      conditioning[[i]] <- c(conditioning[[i]], lead$variant_index[keep[j]])
    }
  }

  lead <- if (length(lead_rounds)) do.call(rbind, lead_rounds) else lead_template
  nominal <- if (!return_nominal) NULL else nominal_template
  if (length(nominal_parts)) nominal <- as.data.frame(do.call(arrow::Table$create, nominal_parts))
  if (!is.null(output)) {
    arrow::write_parquet(lead, file.path(output$path, "lead.parquet"))
    if (length(output$files)) nominal <- arrow::open_dataset(
      file.path(output$path, "nominal"), format = "parquet",
      partitioning = arrow::hive_partition(chromosome = arrow::utf8(), round = arrow::int32(),
                                            null_fallback = "")
    )
  }
  list(nominal = nominal, lead = lead, metadata = metadata)
}

fastqtl_scalar <- function(x, name, minimum, maximum = Inf, integer = FALSE) {
  if (integer) maximum <- min(maximum, .Machine$integer.max)
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < minimum || x > maximum || (integer && x != floor(x))) {
    stop(name, " must be a ", if (integer) "whole number" else "number",
         " between ", minimum, " and ", maximum, call. = FALSE)
  }
}

fastqtl_ids <- function(x, n, field) {
  x <- as.character(x)
  if (length(x) != n || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
    stop(field, " must match the FBM or table dimension and be nonempty and unique",
         call. = FALSE)
  }
  x
}

fastqtl_match <- function(x, table, field) {
  index <- match(x, table)
  if (anyNA(index)) {
    stop("IDs absent from ", field, ": ", paste(head(x[is.na(index)], 3L), collapse = ", "),
         call. = FALSE)
  }
  index
}

fastqtl_positions <- function(x, n, field) {
  if (length(x) != n || !is.numeric(x) || any(!is.finite(x))) {
    stop(field, " must contain finite numeric coordinates", call. = FALSE)
  }
  as.double(x)
}

fastqtl_chromosomes <- function(x, n, field) {
  x <- as.character(x)
  if (length(x) != n || anyNA(x) || any(!nzchar(x))) {
    stop(field, " must contain a chromosome for every row", call. = FALSE)
  }
  x
}

fastqtl_design <- function(design) {
  design <- as.data.frame(design)
  if (anyNA(design)) stop("design must have complete covariates")
  names(design) <- if (ncol(design)) paste0("covar", seq_len(ncol(design))) else character()
  # Single-level categorical predictors are constant with the intercept.
  constant <- vapply(design, function(x) {
    (is.factor(x) || is.character(x)) && length(unique(x)) <= 1L
  }, logical(1L))
  matrix <- stats::model.matrix(~ ., data = design[, !constant, drop = FALSE])
  if (nrow(matrix) != nrow(design) || any(!is.finite(matrix))) {
    stop("design must yield a complete finite numeric model matrix")
  }
  # Normalize columns so rank decisions do not depend on covariate units.
  scale <- apply(abs(matrix), 2L, max)
  matrix <- sweep(matrix, 2L, pmax(scale, .Machine$double.xmin), "/")
  qr <- qr(matrix)
  qr.Q(qr)[, seq_len(qr$rank), drop = FALSE]
}

fastqtl_windows <- function(g_chr, positions, p_chr, lower, upper) {
  ord <- order(g_chr, positions, method = "radix")
  groups <- split(seq_along(ord), g_chr[ord])
  first <- rep.int(1L, length(p_chr))
  last <- integer(length(p_chr))
  by_pheno <- split(seq_along(p_chr), p_chr)
  for (chr in intersect(names(by_pheno), names(groups))) {
    g <- groups[[chr]]
    p <- by_pheno[[chr]]
    pos <- positions[ord[g]]
    offset <- g[1L] - 1L
    first[p] <- offset + findInterval(lower[p], pos, left.open = TRUE) + 1L
    last[p] <- offset + findInterval(upper[p], pos)
  }
  list(order = ord, first = first, last = last)
}

fastqtl_batches <- function(active, candidate_counts, batch_size, block_bytes, return_nominal) {
  if (!return_nominal) {
    return(split(active, ceiling(seq_along(active) / batch_size)))
  }
  max_rows <- max(1, floor(block_bytes / 128))
  ends <- integer(length(active))
  n_batches <- 0L
  current_rows <- 0
  current_size <- 0L
  for (i in seq_along(active)) {
    rows <- candidate_counts[active[i]]
    if (current_size > 0L && (current_size >= batch_size || current_rows + rows > max_rows)) {
      n_batches <- n_batches + 1L
      ends[n_batches] <- i - 1L
      current_rows <- 0
      current_size <- 0L
    }
    current_size <- current_size + 1L
    current_rows <- current_rows + rows
  }
  ends[n_batches + 1L] <- length(active)
  ends <- ends[seq_len(n_batches + 1L)]
  Map(function(start, end) active[seq.int(start, end)], c(0L, head(ends, -1L)) + 1L, ends)
}

fastqtl_seed <- function(pheno, seed, round) {
  modulus <- 2147483647
  hash <- (as.double(seed) + 65537 * round) %% modulus
  for (value in utf8ToInt(enc2utf8(pheno))) hash <- (131 * hash + value) %% modulus
  as.integer(hash)
}

fastqtl_import_batch <- function(batch) {
  arrow::RecordBatch$import_from_c(batch$array, batch$schema)
}

fastqtl_nominal_template <- function(permutation) {
  nominal <- data.frame(
    pheno = character(), chromosome = character(), snp = character(),
    beta = double(), se = double(), t_stat = double(), pvalue = double(),
    round = integer(), stringsAsFactors = FALSE
  )
  if (permutation) {
    nominal$cor <- double()
    nominal$p_perm <- double()
    nominal$p_beta <- double()
    nominal$p_emp2 <- double()
  }
  nominal
}

fastqtl_lead <- function(pheno, chromosome, round, seed, fit = NULL,
                         snp_ids = character(), map = NULL, n_cis = 0L,
                         conditioned = character(), status = character(), n_perm = 0L) {
  value <- function(name, missing = NA_real_) {
    if (!length(pheno)) return(missing[FALSE])
    x <- fit[[name]]
    if (length(x) != 1L) missing else x
  }
  at_lead <- function(x, missing) {
    if (!length(pheno)) return(missing[FALSE])
    if (is.na(lead) || is.null(x)) missing else x[lead]
  }
  allele <- function(name) {
    if (!length(pheno)) return(character())
    if (is.na(column) || !name %in% names(map)) NA_character_ else as.character(map[[name]][column])
  }
  lead <- value("lead", NA_integer_)
  column <- at_lead(fit$column, NA_integer_)
  exceedances <- value("exceedances", NA_integer_)
  summary <- data.frame(
    pheno = pheno, chromosome = chromosome, round = as.integer(round),
    snp = snp_ids[column],
    variant_index = column, allele1 = allele("allele1"), allele2 = allele("allele2"),
    beta = at_lead(fit$beta, NA_real_), se = at_lead(fit$se, NA_real_),
    pvalue = at_lead(fit$p, NA_real_),
    n_cis = rep_len(as.integer(n_cis), length(pheno)),
    n_tested = value("n_tested", 0L), exceedances = exceedances,
    p_empirical = if (n_perm > 0L) (exceedances + 1) / (n_perm + 1) else rep(NA_real_, length(pheno)),
    effective_df = value("effective_df"), shape1 = value("shape1"), shape2 = value("shape2"),
    p_effective = value("p_effective"), p_beta = value("p_beta"),
    qvalue = rep(NA_real_, length(pheno)), seed = unname(seed),
    conditioning_snps = rep_len(paste(conditioned, collapse = ";"), length(pheno)), status = status,
    fit_status = value("fit_status", NA_character_), stringsAsFactors = FALSE
  )
  if (n_perm > 0L) {
    summary$cor <- at_lead(fit$cor, NA_real_)
    summary$p_perm <- at_lead(fit$p_perm, NA_real_)
    summary$p_emp2 <- at_lead(fit$p_emp2, NA_real_)
  }
  summary
}

fastqtl_qvalues <- function(p) {
  keep <- which(is.finite(p) & p >= 0 & p <= 1)
  q <- rep(NA_real_, length(p))
  if (!length(keep)) return(q)
  p <- p[keep]
  lambda <- seq(0.05, 0.95, by = 0.05)
  estimates <- vapply(lambda, function(x) mean(p >= x) / (1 - x), numeric(1L))
  pi0 <- stats::predict(stats::smooth.spline(lambda, estimates, df = 3), x = max(lambda))$y
  if (!is.finite(pi0) || pi0 <= 0) pi0 <- 1
  order <- order(p, decreasing = TRUE)
  q[keep[order]] <- pmin(1, cummin(min(pi0, 1) * length(p) * p[order] / rev(seq_along(p))))
  q
}
