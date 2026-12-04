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
#'   identifier, independent of thread and batch scheduling. Conditional fits
#'   reuse the same shuffled sample orders when permutations are requested.
#' @param n_perm Number of permutations per phenotype.
#' @param threads Maximum number of native workers.
#' @param block_bytes Native scratch budget in bytes.
#' @param do_rint Apply a Blom rank inverse normal transformation.
#' @param min_snps Minimum number of variants in the cis interval.
#' @param conditional_rounds Compatibility alias for the maximum number of
#'   joint conditioning steps; positive values enable conditioning.
#' @param q_threshold Retained for compatibility. Joint stepwise selection uses
#'   `pval_threshold`; lead q-values are reported without gating later steps.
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
#' @param do_conditioning Run native joint stepwise conditioning.
#' @param pval_threshold Nominal lead p-value threshold for stepwise selection.
#' @param max_steps Maximum additional passing steps after the marginal scan.
#' @param do_allbutone Refit each signal conditional on all other selected signals.
#' @param permute_conditioning Run permutations in conditional and all-but-one
#'   fits as well as the marginal fit. Defaults to FALSE; requires permutation mode.
#' @param output_rows Maximum SNP rows per native output chunk and Parquet file.
#'   This bounds the output buffer, not total process memory or per-locus scratch.
#' @param verbose Report progress.
#'
#' @return A list with `nominal`, `lead`, and `metadata`. The lead table
#'   includes one row per scanned phenotype/model, with scan and beta-fit
#'   status, cis and tested counts, nominal and adjusted p-values, and the
#'   cumulative conditioning variant IDs. SNP and lead tables use `step` for
#'   the number of selected genotype covariates (zero for a marginal scan).
#'   In all-but-one scans, `indep` identifies the omitted lead and `step`
#'   counts the other selected variants. There is no `round` output column;
#'   Parquet partitions also use `step`. In permutation mode, `nominal`
#'   also includes `cor`, the residual Pearson correlation, `p_perm`, the
#'   pointwise empirical permutation p-value (EMP1), `p_emp2`, the empirical
#'   permutation p-value using the maximum absolute correlation across the cis
#'   variants (EMP2), and `p_beta`, the fitted FastQTL locus-wide beta CDF
#'   evaluated at the variant's effective-df p-value. `lead$p_emp2` and
#'   `lead$p_beta` summarize the locus-wide discovery test.
#'   `p_emp2` uses an inclusive FastQTL-style correlation comparison with an
#'   eight-machine-epsilon relative roundoff guard, without PLINK's squared-t
#'   tolerance. It replaces the redundant lead `p_empirical` field. EMP1 retains
#'   PLINK-style half-weight ties. Beta fitting is unchanged.
#'   With `output_dir`, per-variant batches are written to Parquet and returned
#'   as an Arrow dataset when there are rows. The lead summary is also written
#'   to `lead.parquet`. Effects are per unit of the
#'   dosage stored in the FBM. The map's `allele1` and `allele2` columns,
#'   where available, are retained as supplied. Covariates are expanded and
#'   rank-reduced with an intercept. Conditional fits add all selected genotype
#'   dosages to the joint covariate design. Only passing steps are emitted.
#'   Conditioned SNP rows have missing statistics. All-but-one results are
#'   returned separately in `allbutone`. Lead rows identify analysis, step,
#'   independent signal and the actual permutation count.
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
                        verbose = FALSE, output_rows = 1000000L,
                        do_conditioning = conditional_rounds > 0L,
                        pval_threshold = 1e-3,
                        max_steps = if (conditional_rounds > 0L) conditional_rounds else 5L,
                        do_allbutone = FALSE, permute_conditioning = FALSE) {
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
  for (field in c("do_conditioning", "do_allbutone", "permute_conditioning")) {
    value <- get(field)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) stop(field, " must be TRUE or FALSE")
  }
  fastqtl_scalar(pval_threshold, "pval_threshold", 0, maximum = 1)
  fastqtl_scalar(max_steps, "max_steps", 0, integer = TRUE)
  if (do_allbutone && !do_conditioning) stop("do_allbutone = TRUE requires do_conditioning = TRUE")
  if (permute_conditioning && mode != "permutation") stop("permute_conditioning requires permutation mode")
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
    do_conditioning = do_conditioning, pval_threshold = pval_threshold,
    max_steps = max_steps, do_allbutone = do_allbutone,
    permute_conditioning = permute_conditioning,
    conditioning_method = "joint genotype covariates",
    return_nominal = return_nominal, batch_size = batch_size, block_bytes = block_bytes,
    output_rows = output_rows, output_interface = "Arrow C Data",
    package_version = as.character(utils::packageVersion("bigQTL"))
  )
  permutation <- mode == "permutation"
  nominal_template <- fastqtl_nominal_template(permutation, do_conditioning)
  lead_template <- fastqtl_lead(character(), character(), integer(), integer(), n_perm = n_perm,
                                permutation = permutation)
  output <- if (!is.null(output_dir)) fastqtl_output_open(output_dir)
  nominal_parts <- list()
  allbutone_parts <- list()
  lead_parts <- list()
  output_snp_ids <- enc2utf8(snp_ids)
  output_pheno_ids <- enc2utf8(phenos)
  output_chromosomes <- enc2utf8(p_chr)
  active <- seq_along(phenos)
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
    seeds <- vapply(phenos[index], fastqtl_seed, integer(1L), seed = seed, step = 0L)
    if (verbose) message("Native batch ", batch, "/", length(batches))
    sink <- if (!is.null(output)) {
      chromosome <- p_chr[index[1L]]
      function(batch) {
        imported <- fastqtl_import_batch(batch)
        fastqtl_output_write_batch(output, chromosome, batch$step, imported,
                                  analysis = batch$analysis)
        output$pending_rows <- output$pending_rows + imported$num_rows
        rm(imported)
        # Imported buffers are outside R's vector heap. Amortize collection
        # over rows, including when many small conditional files are written.
        if (output$pending_rows >= output_rows) {
          gc(verbose = FALSE)
          output$pending_rows <- 0
        }
        invisible(NULL)
      }
    } else NULL
    result <- .Call(
      "bigqtl_scan", geno, pheno, g_rows, p_rows, windows$order,
      windows$first[index], windows$last[index], p_cols[index], basis, seeds,
      fixed_permutations, as.integer(n_perm), as.integer(threads), as.double(block_bytes),
      do_rint, rep(list(integer()), length(index)), ordered_positions,
      cbind(start = starts[index], end = ends[index]), return_nominal,
      list(phenotype_ids = output_pheno_ids[index], snp_ids = output_snp_ids,
           chromosomes = output_chromosomes[index], step = 0L,
           max_rows = as.integer(output_rows), sink = sink,
           conditioning = list(enabled = do_conditioning, max_steps = as.integer(max_steps),
                               pval_threshold = pval_threshold, allbutone = do_allbutone,
                               permute = permute_conditioning)),
      PACKAGE = "bigQTL"
    )
    if (!is.null(output) && output$pending_rows > 0) {
      gc(verbose = FALSE)
      output$pending_rows <- 0
    }
    leads <- lapply(seq_along(result$leads), function(j) {
      fit <- result$leads[[j]]
      local_index <- if (is.null(fit$phenotype_index)) j else fit$phenotype_index
      i <- index[local_index]
      step <- if (is.null(fit$step)) 0L else fit$step
      actual_permutations <- if (is.null(fit$n_perm)) n_perm else fit$n_perm
      conditioned <- if (is.null(fit$conditioning_indices)) character() else snp_ids[fit$conditioning_indices]
      lead <- fastqtl_lead(phenos[i], p_chr[i], step, seeds[local_index], fit, snp_ids, map,
                          if (short[i]) candidate_counts[i] else fit$n_cis, conditioned,
                          if (short[i]) "insufficient_cis" else fit$status,
                          actual_permutations, permutation = permutation)
      if (do_conditioning) {
        lead$analysis <- fit$analysis
        lead$indep <- as.integer(fit$indep)
        lead$n_perm <- as.integer(actual_permutations)
      }
      lead
    })
    if (length(leads)) lead_parts[[length(lead_parts) + 1L]] <- do.call(rbind, leads)
    if (return_nominal && is.null(output) && length(result$batches)) {
      for (part in result$batches) {
        imported <- fastqtl_import_batch(part)
        if (identical(part$analysis, "allbutone")) {
          allbutone_parts[[length(allbutone_parts) + 1L]] <- imported
        } else nominal_parts[[length(nominal_parts) + 1L]] <- imported
      }
    }
  }
  lead <- if (length(lead_parts)) do.call(rbind, lead_parts) else lead_template
  if (do_conditioning && !nrow(lead)) {
    lead$analysis <- character()
    lead$indep <- integer()
    lead$n_perm <- integer()
  }
  if (nrow(lead)) {
    lead <- lead[order(match(lead$pheno, phenos), method = "radix"), , drop = FALSE]
    if (do_conditioning) {
      # NA indep identifies stepwise; use an explicit value for grouping.
      families <- paste(lead$analysis, lead$step, ifelse(is.na(lead$indep), 0L, lead$indep), sep = ":")
      for (family in unique(families)) {
        keep <- which(families == family)
        lead$qvalue[keep] <- fastqtl_qvalues(lead$p_beta[keep])
      }
    } else lead$qvalue <- fastqtl_qvalues(lead$p_beta)
    rownames(lead) <- NULL
  }
  nominal <- if (!return_nominal) NULL else nominal_template
  allbutone <- NULL
  if (length(nominal_parts)) nominal <- as.data.frame(do.call(arrow::Table$create, nominal_parts))
  if (length(allbutone_parts)) allbutone <- as.data.frame(do.call(arrow::Table$create, allbutone_parts))
  if (!is.null(output)) {
    arrow::write_parquet(lead, file.path(output$path, "lead.parquet"))
    open_parts <- function(analysis) {
      path <- file.path(output$path, analysis)
      if (!dir.exists(path) || !length(list.files(path, pattern = "[.]parquet$", recursive = TRUE))) return(NULL)
      arrow::open_dataset(path, format = "parquet",
                          partitioning = arrow::hive_partition(chromosome = arrow::utf8(),
                                                               step = arrow::int32(), null_fallback = ""))
    }
    saved <- open_parts(if (do_conditioning) "stepwise" else "nominal")
    if (!is.null(saved)) nominal <- saved
    allbutone <- open_parts("allbutone")
    metadata$output_root <- output$path
  }
  list(nominal = nominal, allbutone = allbutone, lead = lead, metadata = metadata)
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
  predictors <- design[, !constant, drop = FALSE]
  matrix <- if (ncol(predictors)) stats::model.matrix(~ ., data = predictors) else
    matrix(1, nrow = nrow(design), ncol = 1L)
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

fastqtl_seed <- function(pheno, seed, step) {
  modulus <- 2147483647
  hash <- (as.double(seed) + 65537 * step) %% modulus
  for (value in utf8ToInt(enc2utf8(pheno))) hash <- (131 * hash + value) %% modulus
  as.integer(hash)
}

fastqtl_import_batch <- function(batch) {
  arrow::RecordBatch$import_from_c(batch$array, batch$schema)
}

fastqtl_nominal_template <- function(permutation, conditioning = FALSE) {
  nominal <- data.frame(
    pheno = character(), chromosome = character(), snp = character(),
    beta = double(), se = double(), t_stat = double(), pvalue = double(),
    step = integer(), stringsAsFactors = FALSE
  )
  if (permutation) {
    nominal$cor <- double()
    nominal$p_perm <- double()
    nominal$p_beta <- double()
    nominal$p_emp2 <- double()
  }
  if (conditioning) {
    nominal$analysis <- character()
    nominal$indep <- integer()
    nominal$conditioning_snps <- character()
  }
  nominal
}

fastqtl_lead <- function(pheno, chromosome, step, seed, fit = NULL,
                         snp_ids = character(), map = NULL, n_cis = 0L,
                         conditioned = character(), status = character(), n_perm = 0L,
                         permutation = n_perm > 0L) {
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
    pheno = pheno, chromosome = chromosome, step = as.integer(step),
    snp = snp_ids[column],
    variant_index = column, allele1 = allele("allele1"), allele2 = allele("allele2"),
    beta = at_lead(fit$beta, NA_real_), se = at_lead(fit$se, NA_real_),
    pvalue = at_lead(fit$p, NA_real_),
    n_cis = rep_len(as.integer(n_cis), length(pheno)),
    n_tested = value("n_tested", 0L), exceedances = exceedances,
    effective_df = value("effective_df"), shape1 = value("shape1"), shape2 = value("shape2"),
    p_effective = value("p_effective"), p_beta = value("p_beta"),
    qvalue = rep(NA_real_, length(pheno)), seed = unname(seed),
    conditioning_snps = rep_len(paste(conditioned, collapse = ";"), length(pheno)), status = status,
    fit_status = value("fit_status", NA_character_), stringsAsFactors = FALSE
  )
  if (permutation) {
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
