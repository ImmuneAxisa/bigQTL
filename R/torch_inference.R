# The same scan callback evaluates marginal, forward and all-but-one models.
# Keep the permutation stream fixed when the covariate projection changes.
torchqtl_inference <- function(bigpheno, bigsnp, pheno_coord, design, cis_window,
                               do_rint, min_snps, output_dir, verbose, mode, options) {
  defaults <- list(n_perm = 10000L, seed = 1L, fixed_permutations = NULL,
                   perm_batch = 128L, block_variants = 128L, block_bytes = 64 * 1024^2,
                   dtype = "float32", device = "cpu", fdr = 0.05, lambda = NULL, gene_thresholds = NULL,
                   selection_p = "beta", subset = NULL, discovery = NULL, return_nominal = TRUE,
                   paired_covariates = NULL)
  if (!is.list(options) || length(names(options)) != length(options) ||
      anyDuplicated(names(options)) || any(!names(options) %in% names(defaults))) {
    stop("Unknown, duplicated or unnamed torch inference option")
  }
  opt <- defaults
  opt[names(options)] <- options
  if (!is.null(opt$fixed_permutations) && !("n_perm" %in% names(options)))
    opt$n_perm <- ncol(opt$fixed_permutations)
  for (field in c("perm_batch", "block_variants", "n_perm"))
    fastqtl_scalar(opt[[field]], field, 1, integer = TRUE)
  fastqtl_scalar(opt$n_perm, "n_perm", 2, integer = TRUE)
  fastqtl_scalar(opt$block_bytes, "block_bytes", 1)
  fastqtl_scalar(min_snps, "min_snps", 1, integer = TRUE)
  fastqtl_scalar(opt$fdr, "fdr", 0, maximum = 1)
  opt$dtype <- match.arg(opt$dtype, c("float32", "float64"))
  opt$device <- torchqtl_device(opt$device, opt$dtype)
  opt$selection_p <- match.arg(opt$selection_p, c("beta", "empirical", "nominal"))
  for (flag in list(do_rint, opt$return_nominal))
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) stop("Expected a single logical flag")
  if (!nrow(pheno_coord)) stop("At least one phenotype is required for discovery")
  if (is.null(opt$gene_thresholds) && opt$selection_p != "beta")
    stop("Manual gene_thresholds are required for an alternative selection_p")
  if (!is.null(opt$gene_thresholds)) {
    if (mode != "independent" || !is.null(opt$subset)) stop("Manual thresholds require independent mode and specify the subset")
    g <- opt$gene_thresholds
    if (!is.data.frame(g) || !all(c("pheno_name", "threshold") %in% names(g)) ||
        !nrow(g) || anyDuplicated(g$pheno_name) || !all(g$pheno_name %in% pheno_coord$pheno_name) ||
        !is.numeric(g$threshold) || any(!is.finite(g$threshold) | g$threshold <= 0 | g$threshold > 1))
      stop("gene_thresholds requires unique known pheno_name and finite threshold in (0,1]")
    if (opt$selection_p == "empirical" && any(g$threshold < 1 / (1 + opt$n_perm)))
      stop("Empirical threshold is below the attainable permutation resolution")
    pheno_coord <- pheno_coord[match(g$pheno_name, pheno_coord$pheno_name), , drop = FALSE]
  }
  if (!is.null(opt$subset) && (mode != "independent" || anyDuplicated(opt$subset) ||
      !all(opt$subset %in% pheno_coord$pheno_name))) stop("Invalid independent subset")
  input <- torchqtl_prepare_input(bigpheno, bigsnp, pheno_coord, design, cis_window, opt$paired_covariates)
  orders <- torchqtl_orders(length(input$sample_ids), opt$n_perm, opt$seed, opt$fixed_permutations)

  saved <- opt$discovery
  global_discovery <- is.null(opt$gene_thresholds)
  if (!is.null(saved) && (mode != "independent" || !global_discovery ||
      !is.list(saved) || !isTRUE(saved$global_discovery) ||
      !identical(saved$lead$pheno, input$phenotype_ids))) {
    stop("Saved discovery is incompatible with the supplied inputs or discovery settings")
  }

  signature <- NULL
  if (global_discovery) {
    if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest for torch discovery provenance")
    # Stream bytes from the backing files. A memory-mapped edit can preserve
    # timestamps, and a timestamp change alone does not affect a fitted model.
    backing <- function(fbm) {
      path <- normalizePath(fbm$backingfile, mustWork = TRUE)
      list(path = path, sha256 = digest::digest(file = path, algo = "sha256"),
           dimensions = dim(fbm), type = fbm$type,
           code256 = if (inherits(fbm, "FBM.code256")) fbm$code256)
    }
    provenance <- list(backing(input$geno), backing(input$pheno), bigsnp$map,
      pheno_coord, input$sample_ids, input$g_rows, input$p_rows, input$phenotype_columns,
      input$C, opt$dtype, do_rint, min_snps, cis_window, opt$n_perm, opt$seed,
      opt$fixed_permutations, opt$fdr, opt$lambda, device = opt$device, estimability = 1L)
    if (length(input$paired$phenotypes)) {
      provenance$paired <- list(backing(input$paired$fbm), input$paired$rows, input$paired$columns)
    }
    signature <- digest::digest(provenance, algo = "sha256")
  }
  if (!is.null(saved) && !identical(saved$signature, signature)) {
    stop("Saved discovery is incompatible with the supplied inputs or discovery settings. ",
         "Recompute discovery if the data changed or the saved result predates FBM content hashing.")
  }

  output <- torchqtl_output_open(output_dir)
  if (!is.null(output)) on.exit(unlink(output$staging, recursive = TRUE), add = TRUE)
  template <- torchqtl_marginal_template()
  templates <- if (opt$return_nominal) list(marginal = template)
  if (opt$return_nominal && mode == "independent") {
    templates$stepwise <- template
    templates$allbutone <- template
  }
  parts <- stats::setNames(vector("list", length(templates)), names(templates))
  memory_retries <- 0L
  variant_limit <- opt$block_variants
  batch_limit <- opt$perm_batch
  qr_device <- opt$device
  scan <- function(i, conditioning_indices = integer(), analysis = "marginal", rank = 1L, marginal_rows_only = FALSE) {
    gene <- input$phenotype_ids[i]
    if (verbose) message("Torch ", analysis, " scan for ", gene, " (rank ", rank, ")")
    # Keep the phenotype's paired adjustment in every model. Only the
    # selected SNP dosages change between discovery and the rescans.
    C <- torchqtl_phenotype_design(input, i)
    if (length(conditioning_indices)) {
      # The current model needs all selected columns, but decoding and
      # device imputation share the same bounded scratch budget as a scan.
      n <- length(input$sample_ids)
      dosages <- matrix(NA_real_, nrow = n, ncol = length(conditioning_indices))
      limit <- min(variant_limit, max(1, floor(opt$block_bytes / (256 * n))))
      offset <- 1L
      while (offset <= length(conditioning_indices)) {
        attempt <- torchqtl_retry_tile(function(width) {
          tile <- torchqtl_read_tile(input, i, offset, width, opt$block_bytes,
                                     candidates = conditioning_indices)
          if (nrow(tile$excluded)) stop("A selected conditioning variant became ineligible")
          torchqtl_impute_tile(tile, opt$dtype, opt$device)
        }, min(limit, length(conditioning_indices) - offset + 1L))
        limit <- attempt$limit
        memory_retries <<- memory_retries + attempt$retries
        last <- offset + nrow(attempt$value) - 1L
        dosages[, offset:last] <- t(attempt$value)
        offset <- last + 1L
      }
      C <- cbind(C, dosages)
    }
    emit <- function(batch) {
      batch$pheno <- gene
      batch$chromosome <- input$chromosomes[i]
      batch$step <- as.integer(length(conditioning_indices))
      batch$analysis <- analysis
      batch$indep <- if (analysis == "allbutone") as.integer(rank) else NA_integer_
      batch$conditioning_snps <- paste(input$variant_ids[conditioning_indices], collapse = ";")
      batch <- batch[names(template)]
      if (is.null(output)) parts[[analysis]][[length(parts[[analysis]]) + 1L]] <<- batch else
        fastqtl_output_write_batch(output, input$chromosomes[i], length(conditioning_indices), batch, analysis)
    }
    n_cis <- length(torchqtl_window_indices(input, i))
    row <- data.frame(pheno = gene, chromosome = input$chromosomes[i], snp = NA_character_,
                      variant_index = NA_integer_, r = NA_real_, beta = NA_real_, se = NA_real_,
                      pvalue = NA_real_, df = nrow(C) - ncol(C) - 2L, n_cis = n_cis,
                      n_tested = 0L, status = "insufficient_cis", p_empirical = NA_real_,
                      p_beta = NA_real_, effective_df = NA_real_, p_effective = NA_real_,
                      shape1 = NA_real_, shape2 = NA_real_, exceedances = NA_integer_,
                      fit_status = "unavailable", stringsAsFactors = FALSE)
    if (n_cis < min_snps) return(row)
    if (row$df <= 0L) { row$status <- "no_residual_df"; return(row) }
    fit <- torchqtl_perm_scan(input, i, C, orders, variant_limit, opt$block_bytes,
                              batch_limit, opt$dtype, do_rint,
                              emit = if (opt$return_nominal) emit, excluded = conditioning_indices,
                              device = opt$device, compute_null = !marginal_rows_only)
    variant_limit <<- fit$block_variants
    if (!marginal_rows_only) batch_limit <<- fit$perm_batch
    if (ncol(C)) qr_device <<- fit$qr_device
    memory_retries <<- memory_retries + fit$memory_retries
    if (marginal_rows_only) return(invisible(NULL))
    fields <- c("r", "beta", "se", "pvalue", "df", "n_tested", "status")
    row[fields] <- fit[fields]
    if (is.na(fit$lead) || fit$status != "ok") return(row)
    row$variant_index <- fit$lead
    row$snp <- input$variant_ids[fit$lead]
    observed_r2 <- fit$r^2
    if (opt$dtype == "float32") {
      observed_r2 <- readBin(writeBin(observed_r2, raw(), size = 4L), "double", n = 1L, size = 4L)
    }
    calibration <- torchqtl_calibrate(fit$maxima, fit$r, fit$df, observed_r2)
    row[names(calibration)] <- calibration
    row
  }
  discovery <- if (!is.null(saved)) saved$lead else do.call(rbind, lapply(seq_along(input$phenotype_ids), scan))
  replay_marginal <- !is.null(saved) && opt$return_nominal
  if (replay_marginal) {
    # Restore the per-variant marginal table using observation-only tiles.
    # The saved discovery remains the source of the global cutoff and leads.
    for (i in seq_along(input$phenotype_ids)) scan(i, marginal_rows_only = TRUE)
  }
  pi0 <- if (is.null(saved)) NA_real_ else saved$pi0
  if (is.null(saved)) {
    discovery$qvalue <- discovery$cutoff <- NA_real_
    discovery$eligible <- FALSE
    if (is.null(opt$gene_thresholds)) {
      valid <- is.finite(discovery$p_beta)
      if (any(valid)) {
        family <- torchqtl_discovery(discovery$p_beta[valid], opt$fdr, opt$lambda)
        discovery$qvalue[valid] <- family$qvalue
        discovery$cutoff <- family$cutoff
        discovery$eligible[valid] <- family$passing
        pi0 <- family$pi0
      }
    }
  }
  persisted <- list(lead = discovery, signature = signature, pi0 = pi0,
                    global_discovery = global_discovery)
  selection <- if (mode == "independent")
    torchqtl_independent(input, discovery, scan, opt$gene_thresholds, opt$selection_p, opt$subset)
  if (!is.null(output)) {
    saveRDS(persisted, file.path(output$path, "discovery.rds"))
    for (name in names(selection)) arrow::write_parquet(selection[[name]], file.path(output$path, paste0(name, ".parquet")))
    arrow::write_parquet(discovery, file.path(output$path, "lead.parquet"))
  }
  tables <- torchqtl_output_finish(output, parts, templates)
  c(tables, list(lead = discovery, discovery = persisted, metadata = list(engine = "torch", device = opt$device, dtype = opt$dtype,
           qr_device = qr_device, block_variants = variant_limit, perm_batch = batch_limit,
           host_operations = c("distribution tails", "beta calibration", "q-values",
                                if (opt$device == "mps" && qr_device == "cpu") "covariate QR"), memory_retries = memory_retries,
           mode = mode, seed = opt$seed, n_perm = opt$n_perm, fixed_permutations = !is.null(opt$fixed_permutations),
           sample_ids = input$sample_ids, do_rint = do_rint, min_snps = min_snps,
           paired_phenotypes = input$paired$phenotypes, reused_discovery = !is.null(saved), replayed_marginal = replay_marginal,
           fdr = opt$fdr, pi0 = pi0, selection_p = opt$selection_p, gene_thresholds = opt$gene_thresholds)), selection)
}
