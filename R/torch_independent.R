# Decision controller for ungrouped independent cis mapping. The scan callback
# owns regression, permutations, and any full-window output. The controller
# operates on compact one-row summaries and original FBM variant indices.
torchqtl_independent <- function(input, discovery, scan, gene_thresholds = NULL,
                                 selection_p = "beta", subset = NULL) {
  selection_p <- match.arg(selection_p, c("beta", "empirical", "nominal"))
  if (!is.function(scan)) stop("scan must be a function", call. = FALSE)
  if (!is.data.frame(discovery) || !"pheno" %in% names(discovery)) {
    stop("discovery must be a data frame with pheno IDs", call. = FALSE)
  }
  discovery_ids <- fastqtl_ids(discovery$pheno, nrow(discovery), "discovery phenotype IDs")
  fastqtl_match(discovery_ids, input$phenotype_ids, "input phenotypes")
  manual <- !is.null(gene_thresholds)
  if (manual) {
    if (!is.data.frame(gene_thresholds) ||
        !all(c("pheno_name", "threshold") %in% names(gene_thresholds))) {
      stop("gene_thresholds must contain pheno_name and threshold", call. = FALSE)
    }
    genes <- fastqtl_ids(gene_thresholds$pheno_name, nrow(gene_thresholds), "manual phenotype IDs")
    fastqtl_match(genes, input$phenotype_ids, "input phenotypes")
    cutoffs <- gene_thresholds$threshold
    if (!is.numeric(cutoffs) || any(!is.finite(cutoffs)) || any(cutoffs <= 0 | cutoffs > 1)) {
      stop("manual thresholds must be finite numbers in (0, 1]", call. = FALSE)
    }
  } else {
    if (selection_p != "beta") {
      stop("discovery selection uses beta p-values; provide gene_thresholds for another scale", call. = FALSE)
    }
    if (!all(c("cutoff", "eligible", "p_beta") %in% names(discovery))) {
      stop("discovery must contain cutoff, eligible and p_beta", call. = FALSE)
    }
    if (!is.logical(discovery$eligible) || anyNA(discovery$eligible)) {
      stop("discovery eligible must be complete logical values", call. = FALSE)
    }
    genes <- discovery_ids[discovery$eligible]
    cutoffs <- discovery$cutoff[discovery$eligible]
    if (!is.numeric(cutoffs) || any(!is.finite(cutoffs)) || any(cutoffs < 0 | cutoffs > 1) ||
        length(unique(cutoffs)) > 1L) {
      stop("eligible discovery rows must share one finite cutoff in [0, 1]", call. = FALSE)
    }
  }
  if (!is.null(subset)) {
    requested <- fastqtl_ids(subset, length(subset), "subset phenotype IDs")
    fastqtl_match(requested, input$phenotype_ids, "input phenotypes")
    if (manual) fastqtl_match(requested, genes, "manual phenotype IDs")
    # Keep input discovery order. Subsetting must never derive a new cutoff.
    keep <- genes %in% requested
    genes <- genes[keep]
    cutoffs <- cutoffs[keep]
  }
  traces <- list()
  independent <- list()
  for (gene_number in seq_along(genes)) {
    gene <- genes[gene_number]
    i <- match(gene, input$phenotype_ids)
    cutoff <- cutoffs[gene_number]
    discovery_index <- match(gene, discovery_ids)
    seed <- if (!is.na(discovery_index)) discovery[discovery_index, , drop = FALSE] else
      scan(i, integer(), analysis = "marginal", rank = 1L)
    seed <- torchqtl_signal_row(seed, input, gene, cutoff, selection_p, manual,
                                integer(), "marginal", 1L)
    traces[[length(traces) + 1L]] <- seed
    if (!seed$passed) next
    forward <- list(seed)
    conditioning <- integer()
    repeat {
      conditioning <- c(conditioning, forward[[length(forward)]]$variant_index)
      row <- scan(i, conditioning, analysis = "stepwise", rank = length(forward) + 1L)
      row <- torchqtl_signal_row(row, input, gene, cutoff, selection_p, manual,
                                 conditioning, "stepwise", length(forward) + 1L)
      if (row$passed && row$variant_index %in% conditioning) {
        row$passed <- FALSE
        row$decision <- "repeated_winner"
      }
      traces[[length(traces) + 1L]] <- row
      if (!row$passed) break
      forward[[length(forward) + 1L]] <- row
    }
    if (length(forward) == 1L) {
      independent[[length(independent) + 1L]] <- seed
      next
    }
    # Every backward fit conditions on the immutable original forward set.
    forward_indices <- vapply(forward, function(row) row$variant_index, integer(1L))
    reported <- integer()
    for (rank in seq_along(forward)) {
      conditioned <- forward_indices[-rank]
      row <- scan(i, conditioned, analysis = "allbutone", rank = rank)
      row <- torchqtl_signal_row(row, input, gene, cutoff, selection_p, manual,
                                 conditioned, "allbutone", rank,
                                 forward_snp = forward[[rank]]$snp,
                                 forward_variant_index = forward_indices[rank])
      if (row$passed && row$variant_index %in% reported) {
        row$passed <- FALSE
        row$decision <- "duplicate_winner"
      }
      traces[[length(traces) + 1L]] <- row
      if (row$passed) {
        independent[[length(independent) + 1L]] <- row
        reported <- c(reported, row$variant_index)
      }
    }
  }
  template <- discovery[FALSE, , drop = FALSE]
  template$analysis <- character()
  template$step <- integer()
  template$rank <- integer()
  template$forward_snp <- character()
  template$forward_variant_index <- integer()
  template$conditioning_snps <- character()
  template$cutoff <- double()
  template$selection_p <- character()
  template$selection_pvalue <- double()
  template$cutoff_source <- character()
  template$passed <- logical()
  template$decision <- character()
  list(independent = torchqtl_bind_signals(independent, template),
       trace = torchqtl_bind_signals(traces, template))
}

torchqtl_signal_row <- function(row, input, gene, cutoff, selection_p, manual,
                                conditioning, analysis, rank,
                                forward_snp = NULL, forward_variant_index = NULL) {
  required <- c("pheno", "snp", "variant_index", "df", "status")
  p_column <- c(beta = "p_beta", empirical = "p_empirical", nominal = "pvalue")[[selection_p]]
  if (!is.data.frame(row) || nrow(row) != 1L ||
      !all(c(required, p_column) %in% names(row)) || !identical(as.character(row$pheno), gene)) {
    stop("scan must return one summary row for ", gene, " with model identity and p-value", call. = FALSE)
  }
  decision <- "selected"
  if (is.na(row$status) || row$status != "ok") decision <- "scan_status"
  else if (!is.finite(row$df) || row$df <= 0) decision <- "invalid_df"
  else if (!is.finite(row[[p_column]]) || row[[p_column]] < 0 || row[[p_column]] > 1) decision <- "invalid_pvalue"
  else if (row[[p_column]] > cutoff) decision <- "threshold_failed"
  if (decision == "selected") {
    index <- row$variant_index
    if (!is.numeric(index) || is.na(index) || index != floor(index) ||
        index < 1L || index > length(input$variant_ids) ||
        !identical(as.character(row$snp), input$variant_ids[index])) {
      stop("scan winner ID and variant_index disagree for ", gene, call. = FALSE)
    }
  }
  if (selection_p == "empirical" && "n_perm" %in% names(row) &&
      is.finite(row$n_perm) && cutoff < 1 / (row$n_perm + 1)) {
    stop("empirical threshold is below the attainable minimum 1/(n_perm + 1) for ", gene,
         call. = FALSE)
  }
  row$variant_index <- as.integer(row$variant_index)
  row$analysis <- analysis
  row$step <- as.integer(length(conditioning))
  row$rank <- as.integer(rank)
  row$forward_snp <- if (is.null(forward_snp)) as.character(row$snp) else as.character(forward_snp)
  row$forward_variant_index <- if (is.null(forward_variant_index)) row$variant_index else
    as.integer(forward_variant_index)
  row$conditioning_snps <- paste(input$variant_ids[conditioning], collapse = ";")
  row$cutoff <- cutoff
  row$selection_p <- selection_p
  row$selection_pvalue <- row[[p_column]]
  row$cutoff_source <- if (manual) "manual_gene" else "discovery"
  row$passed <- decision == "selected"
  row$decision <- decision
  row
}

# Summary schemas can include calibration fields absent from a synthetic or
# failed scan. Fill with typed missing values from an existing column prototype.
torchqtl_bind_signals <- function(rows, template) {
  if (!length(rows)) return(template)
  columns <- unique(c(names(template), unlist(lapply(rows, names), use.names = FALSE)))
  prototypes <- c(list(template), rows)
  for (i in seq_along(rows)) {
    for (name in setdiff(columns, names(rows[[i]]))) {
      owner <- which(vapply(prototypes, function(x) name %in% names(x), logical(1L)))[1L]
      rows[[i]][[name]] <- prototypes[[owner]][[name]][NA_integer_]
    }
    rows[[i]] <- rows[[i]][, columns, drop = FALSE]
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}
