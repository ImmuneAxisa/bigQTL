# =========================================================================
# MAIN FUNCTION: Conditional QTL analysis
# =========================================================================

#' Run conditional QTL analysis
#'
#' Performs conditional cis-QTL analysis using stepwise conditioning and
#' all-but-one conditioning on file-backed genotype and phenotype matrices.
#'
#' @param bigpheno bigPheno object with phenotype data (samples x phenotypes)
#' @param bigsnp bigSNP object with genotype data (samples x snps)
#' @param pheno_coord Data frame with pheno_name, chromosome, start, end columns
#' @param design_base Data frame with covariates; row names = sample IDs
#' @param cis_window Padding around phenotype coordinates (default 1e6)
#' @param do_conditioning Logical; perform stepwise conditioning (default TRUE)
#' @param pval_threshold P-value threshold for stepwise conditioning (default 1e-3)
#' @param max_steps Maximum number of stepwise conditioning steps (default 5)
#' @param do_allbutone Logical; perform all-but-one conditioning (default TRUE)
#' @param do_rint Logical; apply RINT transformation to each phenotype (default TRUE)
#' @param min_snps Minimum number of cis-SNPs required to run the QTL analysis
#'   for a phenotype; phenotypes with fewer SNPs are skipped with a warning
#'   (default 20)
#' @param ncores Cores for per-SNP regression within-phenotype (default 1)
#' @param ncores_phenos Cores for across-phenotype parallelisation (default 1)
#' @param output_dir Directory for Parquet output (default "./qtl_results")
#' @param verbose Logical; print per-phenotype progress messages (default FALSE).
#'   Abnormal events (e.g. sd=0, no cis-SNPs) are always emitted as warnings.
#' @param engine Choose native joint scans (default), legacy R, or R torch scans.
#' @param torch_args Named options for R torch scans. Modes are nominal, permutation, independent and interaction.
#'   Set paired_covariates to a bigPheno with one numeric adjustment column per
#'   phenotype. Sample and phenotype IDs match the scan by name. Phenotypes
#'   without a paired column use the shared design. In independent mode, each
#'   paired column is included in discovery and all conditional fits.
#'   Interaction mode requires exposure, a sample-named numeric vector or a matrix with
#'   sample row names and exposure column names. maf_threshold_interaction sets the
#'   single-exposure within-half MAF cutoff (default 0.05). device accepts cpu
#'   (default), cuda, cuda:N, mps or auto. Apple MPS requires float32. On CUDA and MPS,
#'   device_block_bytes optionally caps scratch tiles below the host block_bytes budget.
#'   Independent mapping uses a 0.05 discovery FDR and 10000 permutations by default.
#'   Set n_perm and seed, or supply fixed_permutations (one aligned one-based permutation
#'   per column). Set block_variants, block_bytes and perm_batch to control batching.
#'   dtype selects float32 or float64. fdr and lambda configure q-values. gene_thresholds
#'   takes a table of pheno_name and threshold on the selection_p scale (beta, empirical
#'   or nominal). subset limits conditioning after global discovery. discovery accepts a
#'   previous result's discovery object with the same input and settings. Reuse
#'   checks the contents of the genotype, response and applicable paired FBMs.
#'   return_nominal controls emission of SNP-wise rows in permutation and independent modes.
#' @param fastqtl_args Named arguments for `fastqtl_cis()` overriding inherited
#'   settings. Use `mode = "permutation"` to add initial permutation inference.
#' @param permute_conditioning Run permutations during conditional fits too
#'   (default FALSE). Requires the native engine and permutation mode.
#'
#' @details Torch per-variant result tables use integer \code{fit_status} codes.
#'   \code{0} is an estimable fit, \code{1} is a SNP with no residual variation,
#'   \code{2} is a phenotype with no residual variation, \code{3} is a
#'   rank-deficient joint interaction fit, \code{4} identifies a SNP already
#'   included as a conditioning covariate, and \code{5} indicates numerical
#'   failure. Nonzero codes have unavailable association statistics. The
#'   code applies to every term of a joint interaction fit. Association
#'   summaries report the number of estimable SNPs. Discovery summaries
#'   retain their separate beta-calibration status.
#'
#' @return Native and legacy scans return stepwise, allbutone and their output
#'   directories. Torch scans label per-variant results as marginal (unconditioned),
#'   stepwise (forward conditional), allbutone (backward conditional), or interaction
#'   (genotype-by-exposure). Applicable tables are data frames in memory or Arrow
#'   datasets with matching directory fields on disk. Requested empty tables have
#'   typed schemas. Summary-only scans omit per-variant tables and their paths.
#'   Torch scans also return lead and metadata, plus discovery for permutation and
#'   independent modes and independent and trace summaries for independent mode.
#' @export
run_conditional_qtl <- function(
    bigpheno,                  # bigPheno object with phenotype data (samples x phenotypes)
    bigsnp,                    # bigSNP object with genotype data (samples x snps)
    pheno_coord,               # Data frame with pheno_name, chromosome, start, end columns
    design_base,               # Data frame with covariates; row names = sample IDs
    cis_window = 1e6,          # Padding around phenotype coordinates
    do_conditioning = TRUE,
    pval_threshold = 1e-3,
    max_steps = 5,
    do_allbutone = TRUE,
    do_rint = TRUE,           # Apply RINT transformation to each phenotype when requested
    min_snps = 20,             # Minimum number of cis-SNPs to run analysis
    ncores = 1,                # Cores for per-SNP regression (within-phenotype)
    ncores_phenos = 1,         # Cores for across-phenotype parallelisation
    output_dir = "./qtl_results",
    verbose = FALSE,
    engine = c("fastqtl", "legacy", "torch"),
    fastqtl_args = list(), permute_conditioning = FALSE, torch_args = list()) {

  engine <- match.arg(engine)
  if (engine == "torch") {
    if (length(fastqtl_args)) stop("Use torch_args with the torch engine")
    if (!is.list(torch_args) || length(names(torch_args)) != length(torch_args) ||
        anyDuplicated(names(torch_args)) || any(!nzchar(names(torch_args))))
      stop("torch_args must be a named list of unique options")
    dtype <- if (is.null(torch_args$dtype)) "float32" else
      match.arg(torch_args$dtype, c("float32", "float64"))
    torch_args$device <- torchqtl_device(torch_args[["device"]], dtype)
    default_mode <- if (do_conditioning) "independent" else "nominal"
    mode <- if (is.null(torch_args$mode)) default_mode else
      match.arg(torch_args$mode, c("nominal", "permutation", "independent", "interaction"))
    if (permute_conditioning)
      stop("permute_conditioning is a native-engine option; torch independent mode always uses permutations")
    if (mode == "independent") {
      if ((!missing(do_conditioning) && !do_conditioning) ||
          (!missing(do_allbutone) && !do_allbutone))
        stop("Torch independent mode requires stepwise and all-but-one conditioning")
      if (!missing(pval_threshold) || !missing(max_steps))
        stop("For torch independent mapping use fdr or gene_thresholds in torch_args")
    } else {
      if ((!missing(do_allbutone) && do_allbutone) ||
          (!missing(do_conditioning) && do_conditioning))
        stop("Conditional fits require independent mode")
    }
    torch_args$mode <- NULL
    budget <- torchqtl_scratch_budget(torch_args[["block_bytes"]], torch_args[["device_block_bytes"]],
                                      torch_args$device)
    torch_args$block_bytes <- budget$effective_block_bytes
    torch_args$device_block_bytes <- NULL
    if (mode == "nominal") {
      fit <- torchqtl_scan(bigpheno, bigsnp, pheno_coord, design_base, cis_window,
                           do_rint, min_snps, output_dir, verbose, torch_args)
    } else {
      # Match the tensorQTL analysis defaults unless preprocessing was requested.
      if (missing(do_rint)) do_rint <- FALSE
      if (missing(min_snps)) min_snps <- 1L
      fit <- if (mode == "interaction")
        torchqtl_interaction(bigpheno, bigsnp, pheno_coord, design_base, cis_window,
                             do_rint, min_snps, output_dir, verbose, torch_args) else
        torchqtl_inference(bigpheno, bigsnp, pheno_coord, design_base, cis_window,
                           do_rint, min_snps, output_dir, verbose, mode, torch_args)
    }
    fit$metadata <- c(fit$metadata, budget)
    return(fit)
  }
  if (length(torch_args)) stop("torch_args requires engine = 'torch'")
  if (engine == "fastqtl") {
    if (!is.list(fastqtl_args) ||
        (length(fastqtl_args) && (is.null(names(fastqtl_args)) ||
          any(!nzchar(names(fastqtl_args))) || anyDuplicated(names(fastqtl_args))))) {
      stop("fastqtl_args must be a named list")
    }
    if (do_allbutone && !do_conditioning) {
      stop("do_allbutone = TRUE requires do_conditioning = TRUE")
    }
    settings <- list(
      bigpheno = bigpheno, bigsnp = bigsnp, pheno_coord = pheno_coord,
      design = design_base, cis_window = cis_window, do_rint = do_rint,
      min_snps = min_snps, threads = max(ncores, ncores_phenos),
      output_dir = output_dir, verbose = verbose, mode = "nominal",
      # The joint driver also supplies legacy step-0 metadata for marginal-only calls.
      do_conditioning = TRUE,
      pval_threshold = if (do_conditioning) pval_threshold else 0,
      max_steps = if (do_conditioning) max_steps else 0L, do_allbutone = do_allbutone,
      permute_conditioning = permute_conditioning
    )
    settings[names(fastqtl_args)] <- fastqtl_args
    fit <- do.call(fastqtl_cis, settings)
    root <- fit$metadata$output_root
    stepwise_dir <- if (is.null(root)) NULL else file.path(root, if (settings$do_conditioning) "stepwise" else "nominal")
    allbutone_dir <- if (is.null(root)) NULL else file.path(root, "allbutone")
    if (!is.null(root)) {
      dir.create(stepwise_dir, recursive = TRUE, showWarnings = FALSE)
      dir.create(allbutone_dir, recursive = TRUE, showWarnings = FALSE)
    }
    return(list(stepwise = fit$nominal, allbutone = fit$allbutone,
                stepwise_dir = stepwise_dir, allbutone_dir = allbutone_dir))
  }

  if (isTRUE(permute_conditioning)) stop("permute_conditioning requires the native engine")

  # =====================================================================
  # Resolve sample IDs from design_base row names
  # =====================================================================

  sample_ids <- rownames(design_base)

  if (is.null(sample_ids) || identical(sample_ids, as.character(seq_len(nrow(design_base))))) {
    stop("design_base must have meaningful row names (sample IDs), not default integer row names")
  }

  # Map to genotype row indices
  ind.row.snp <- match(sample_ids, bigsnp$fam$sample.ID)
  if (any(is.na(ind.row.snp))) {
    missing <- sample_ids[is.na(ind.row.snp)]
    stop(sprintf("%d sample ID(s) from design_base not found in bigsnp$fam$sample.ID: %s",
                 length(missing), paste(head(missing, 3), collapse = ", ")))
  }

  # Map to phenotype row indices
  ind.row.pheno <- match(sample_ids, bigpheno$rowData$sample_name)
  if (any(is.na(ind.row.pheno))) {
    missing <- sample_ids[is.na(ind.row.pheno)]
    stop(sprintf("%d sample ID(s) from design_base not found in bigpheno$rowData$sample_name: %s",
                 length(missing), paste(head(missing, 3), collapse = ", ")))
  }

  if (verbose) message(sprintf("  Matched %d samples from design_base to bigsnp and bigpheno",
                               length(sample_ids)))

  # Validate pheno_coord
  required_cols <- c("pheno_name", "chromosome", "start", "end")
  if (!all(required_cols %in% colnames(pheno_coord))) {
    stop(sprintf("pheno_coord must contain columns: %s",
                 paste(required_cols, collapse = ", ")))
  }

  # Validate do_allbutone requires do_conditioning
  if (do_allbutone && !do_conditioning) {
    stop("do_allbutone = TRUE requires do_conditioning = TRUE (stepwise results are needed for all-but-one conditioning)")
  }

  # Create output directories
  stepwise_dir <- file.path(output_dir, "stepwise")
  allbutone_dir <- file.path(output_dir, "allbutone")

  if (!dir.exists(stepwise_dir)) dir.create(stepwise_dir, recursive = TRUE)
  if (!dir.exists(allbutone_dir)) dir.create(allbutone_dir, recursive = TRUE)

  # =====================================================================
  # Process phenotypes (parallelised with mclapply or sequential with lapply)
  # =====================================================================

  phenos <- pheno_coord$pheno_name

  process_fn <- function(pheno) {
    process_pheno(
      pheno          = pheno,
      bigpheno       = bigpheno,
      bigsnp         = bigsnp,
      pheno_coord    = pheno_coord,
      design_base    = design_base,
      ind.row.snp    = ind.row.snp,
      ind.row.pheno  = ind.row.pheno,
      cis_window     = cis_window,
      do_conditioning = do_conditioning,
      pval_threshold = pval_threshold,
      max_steps      = max_steps,
      do_allbutone   = do_allbutone,
      do_rint        = do_rint,
      min_snps       = min_snps,
      ncores         = ncores,
      stepwise_dir   = stepwise_dir,
      allbutone_dir  = allbutone_dir,
      verbose        = verbose
    )
  }

  if (ncores_phenos > 1) {
    parallel::mclapply(phenos, process_fn, mc.cores = ncores_phenos)
  } else {
    lapply(phenos, process_fn)
  }

  # =====================================================================
  # Open and return Parquet datasets
  # =====================================================================

  if (verbose) message("\nOpening Parquet datasets...")

  stepwise_dataset <- arrow::open_dataset(stepwise_dir)

  allbutone_dataset <- if (dir.exists(allbutone_dir) && length(list.files(allbutone_dir)) > 0) {
    arrow::open_dataset(allbutone_dir)
  } else {
    NULL
  }

  if (verbose) message(sprintf("Results saved to: %s", output_dir))

  return(list(
    stepwise     = stepwise_dataset,
    allbutone    = allbutone_dataset,
    stepwise_dir = stepwise_dir,
    allbutone_dir = allbutone_dir
  ))
}


# =========================================================================
# WRAPPER FUNCTION: bigQTL — standard preparation + QTL analysis
# =========================================================================

#' Run bigQTL: standard preparation and conditional QTL analysis
#'
#' A convenience wrapper around \code{run_conditional_qtl()} that optionally
#' computes phenotype and genotype PCs and appends them to
#' \code{design_base} before the scan.
#'
#' @param bigpheno bigPheno object with phenotype data (samples x phenotypes)
#' @param bigsnp bigSNP object with genotype data (samples x snps)
#' @param pheno_coord Data frame with pheno_name, chromosome, start, end columns
#' @param design_base Data frame with covariates; row names = sample IDs
#' @param n_pheno_pcs Number of phenotype PCs to compute and add as covariates
#'   (default 5)
#' @param n_geno_pcs Number of genotype PCs to compute and add as covariates
#'   (default 5)
#' @param exclude_pheno_names Character vector of phenotype names to exclude
#'   from phenotype PCA (e.g. sex-chromosome phenotypes). Default NULL.
#' @param ... Additional arguments passed to \code{run_conditional_qtl()}
#'
#' @return The result of \code{run_conditional_qtl()} for the selected engine and mode.
#' @export
bigQTL <- function(bigpheno, bigsnp, pheno_coord, design_base,
                   n_pheno_pcs = 5, n_geno_pcs = 5,
                   exclude_pheno_names = NULL, ...) {

  keep_ids <- rownames(design_base)
  design_augmented <- design_base
  fastqtl_scalar(n_pheno_pcs, "n_pheno_pcs", 0, integer = TRUE)
  fastqtl_scalar(n_geno_pcs, "n_geno_pcs", 0, integer = TRUE)

  if (n_pheno_pcs > 0) {
    pheno_pcs <- compute_pheno_pcs(
      bigpheno = bigpheno, keep_ids = keep_ids, n_pcs = n_pheno_pcs,
      exclude_pheno_names = exclude_pheno_names
    )
    design_augmented <- cbind(design_augmented, pheno_pcs[keep_ids, , drop = FALSE])
  }

  if (n_geno_pcs > 0) {
    geno_pcs <- compute_geno_pcs(bigsnp, keep_ids = keep_ids, n_pcs = n_geno_pcs)
    design_augmented <- cbind(design_augmented, geno_pcs[keep_ids, , drop = FALSE])
  }

  run_conditional_qtl(
    bigpheno    = bigpheno,
    bigsnp      = bigsnp,
    pheno_coord = pheno_coord,
    design_base = design_augmented,
    ...
  )
}


# =========================================================================
# WRAPPER FUNCTION: marginalQTL — marginal (no conditioning) QTL analysis
# =========================================================================

#' Run marginal QTL analysis (no conditioning)
#'
#' A convenience wrapper around \code{run_conditional_qtl()} that disables
#' both stepwise conditioning and all-but-one conditioning, performing only
#' marginal association testing for each phenotype.
#'
#' @param bigpheno bigPheno object with phenotype data (samples x phenotypes)
#' @param bigsnp bigSNP object with genotype data (samples x snps)
#' @param pheno_coord Data frame with pheno_name, chromosome, start, end columns
#' @param design_base Data frame with covariates; row names = sample IDs
#' @param cis_window Padding around phenotype coordinates (default 1e6)
#' @param do_rint Logical; apply RINT transformation to each phenotype (default TRUE)
#' @param min_snps Minimum number of cis-SNPs required to run the QTL analysis
#'   for a phenotype (default 20)
#' @param ncores Cores for per-SNP regression within-phenotype (default 1)
#' @param ncores_phenos Cores for across-phenotype parallelisation (default 1)
#' @param output_dir Directory for Parquet output (default "./qtl_results")
#' @param verbose Logical; print per-phenotype progress messages (default FALSE)
#' @param engine Choose native FastQTL, legacy R, or R torch scans.
#' @param torch_args Named options for nominal, permutation and interaction R
#'   torch scans. Permutation and interaction default to the supplied phenotype
#'   scale and a one-variant window minimum. Use \code{run_conditional_qtl()}
#'   for independent mapping. See that function for the full torch options.
#'   Set paired_covariates to a bigPheno with one numeric adjustment column per
#'   phenotype. Sample and phenotype IDs match the scan by name. Phenotypes
#'   without a paired column use the shared design.
#' @param fastqtl_args Named arguments for `fastqtl_cis()` overriding inherited
#'   settings.
#'
#' @details For torch result tables, see \code{run_conditional_qtl()} for the
#'   integer \code{fit_status} codes, including aliased SNPs, phenotypes
#'   without residual variation, and rank-deficient interaction models.
#'
#' @return Native and legacy scans return stepwise and its output directory
#'   along with all-but-one placeholders. Torch returns marginal for nominal
#'   and permutation modes or interaction for genotype-by-exposure mode, with
#'   its output directory when written to disk. Torch also returns lead and
#'   metadata, plus discovery in permutation mode.
#' @export
marginalQTL <- function(bigpheno, bigsnp, pheno_coord, design_base,
                        cis_window = 1e6, do_rint = TRUE, min_snps = 20,
                        ncores = 1, ncores_phenos = 1,
                        output_dir = "./qtl_results", verbose = FALSE,
                        engine = c("fastqtl", "legacy", "torch"), fastqtl_args = list(), torch_args = list()) {

  engine <- match.arg(engine)
  if (engine == "torch" && is.list(torch_args) && !is.null(torch_args[["mode"]])) {
    mode <- match.arg(torch_args[["mode"]], c("nominal", "permutation", "interaction", "independent"))
    if (mode == "independent") stop("Use run_conditional_qtl() for torch independent mode")
    if (mode != "nominal") {
      if (missing(do_rint)) do_rint <- FALSE
      if (missing(min_snps)) min_snps <- 1L
    }
    torch_args$mode <- mode
  }

  run_conditional_qtl(
    bigpheno        = bigpheno,
    bigsnp          = bigsnp,
    pheno_coord     = pheno_coord,
    design_base     = design_base,
    cis_window      = cis_window,
    do_conditioning = FALSE,
    do_allbutone    = FALSE,
    do_rint         = do_rint,
    min_snps        = min_snps,
    ncores          = ncores,
    ncores_phenos   = ncores_phenos,
    output_dir      = output_dir,
    verbose         = verbose,
    engine          = engine,
    fastqtl_args    = fastqtl_args,
    torch_args      = torch_args
  )
}


# =========================================================================
# PER-PHENOTYPE FUNCTION: Process a single phenotype
# =========================================================================

#' Process a single phenotype for conditional QTL analysis
#'
#' @param pheno Phenotype name to process
#' @param bigpheno bigPheno object
#' @param bigsnp bigSNP object
#' @param pheno_coord Data frame with phenotype coordinates
#' @param design_base Data frame with covariates
#' @param ind.row.snp Row indices into genotype FBM for samples
#' @param ind.row.pheno Row indices into phenotype FBM for samples
#' @param cis_window Cis window size
#' @param do_conditioning Logical; perform stepwise conditioning
#' @param pval_threshold P-value threshold for stepwise conditioning
#' @param max_steps Maximum number of stepwise conditioning steps (default 5)
#' @param do_allbutone Logical; perform all-but-one conditioning
#' @param do_rint Logical; apply RINT to phenotype
#' @param min_snps Minimum number of cis-SNPs required (default 20)
#' @param ncores Number of cores
#' @param stepwise_dir Output directory for stepwise results
#' @param allbutone_dir Output directory for all-but-one results
#' @param verbose Logical; print per-phenotype progress messages (default FALSE)
#'
#' @return Invisibly NULL (results written to disk)
#' @keywords internal
process_pheno <- function(pheno, bigpheno, bigsnp, pheno_coord,
                          design_base, ind.row.snp, ind.row.pheno,
                          cis_window, do_conditioning, pval_threshold,
                          max_steps = 5, do_allbutone, do_rint,
                          min_snps = 20, ncores, # min cis-SNPs to run analysis
                          stepwise_dir, allbutone_dir, verbose = FALSE) {

  if (verbose) message(sprintf("Processing %s...", pheno))

  # Get phenotype coordinates and index
  pheno_row <- pheno_coord[pheno_coord$pheno_name == pheno, ]
  pheno_idx <- get_pheno_indices(bigpheno, pheno)

  # Extract phenotype for kept individuals
  y <- bigpheno$pheno[ind.row.pheno, pheno_idx]

  # Check for signal before any transformation
  if (stats::sd(y) == 0) {
    warning(sprintf("Skipping %s: sd(y) == 0, phenotype has no signal", pheno))
    return(invisible(NULL))
  }

  # RINT transform
  if (do_rint) {
    y <- rint(y)
  }

  # Get cis SNPs
  cis_result <- get_cis_snps(bigsnp, pheno_chr = pheno_row$chromosome,
                             pheno_start = pheno_row$start,
                             pheno_end = pheno_row$end, cis_window = cis_window)
  snp_indices <- cis_result$indices
  cis_snps_pheno <- cis_result$names

  if (length(snp_indices) < min_snps) {
    warning(sprintf("Skipping %s: found %d cis SNPs, fewer than min_snps = %d",
                    pheno, length(snp_indices), min_snps))
    return(invisible(NULL))
  }

  if (verbose) message(sprintf("  Found %d cis SNPs", length(snp_indices)))

  # ==== Step 0: Marginal testing ====

  results_step0 <- test_snps_with_indices(
    bigsnp      = bigsnp,
    y           = y,
    snp_indices = snp_indices,
    snp_names   = cis_snps_pheno,
    design_base = design_base,
    ind.row     = ind.row.snp,
    ncores      = ncores
  )
  results_step0$step <- 0L
  results_step0$conditioning_snps <- NA_character_
  results_step0 <- results_step0[, c("step", "conditioning_snps",
                                     setdiff(names(results_step0),
                                             c("step", "conditioning_snps")))]

  # ==== Stepwise conditioning ====

  if (do_conditioning) {
    stepwise_result <- run_stepwise(
      results_step0  = results_step0,
      bigsnp         = bigsnp,
      y              = y,
      snp_indices    = snp_indices,
      cis_snps_pheno = cis_snps_pheno,
      design_base    = design_base,
      ind.row.snp    = ind.row.snp,
      pval_threshold = pval_threshold,
      max_steps      = max_steps,
      ncores         = ncores,
      pheno          = pheno,
      verbose        = verbose
    )
    stepwise_all <- stepwise_result$stepwise_tables
    conditioning_snps <- stepwise_result$conditioning_snps
  } else {
    stepwise_all <- list(results_step0)
    conditioning_snps <- character()
  }

  # ==== All-but-one conditioning ====
  # Requires at least 2 conditioning SNPs (need >1 to leave one out)

  if (do_allbutone && length(conditioning_snps) > 1) {
    allbutone_all <- run_allbutone(
      conditioning_snps = conditioning_snps,
      stepwise_tables   = stepwise_all,
      bigsnp            = bigsnp,
      y                 = y,
      snp_indices       = snp_indices,
      cis_snps_pheno    = cis_snps_pheno,
      design_base       = design_base,
      ind.row.snp       = ind.row.snp,
      ncores            = ncores,
      verbose           = verbose
    )
  } else {
    allbutone_all <- list()
  }

  # ==== Write results ====

  pheno_partition <- paste0("pheno=", pheno)

  # Stepwise
  sw_dir <- file.path(stepwise_dir, pheno_partition)
  dir.create(sw_dir, recursive = TRUE, showWarnings = FALSE)
  arrow::write_parquet(do.call(rbind, stepwise_all), file.path(sw_dir, "part-0.parquet"))
  if (verbose) message(sprintf("    Wrote stepwise results to %s", pheno_partition))

  # All-but-one
  if (length(allbutone_all) > 0) {
    abo_dir <- file.path(allbutone_dir, pheno_partition)
    dir.create(abo_dir, recursive = TRUE, showWarnings = FALSE)
    arrow::write_parquet(do.call(rbind, allbutone_all), file.path(abo_dir, "part-0.parquet"))
    if (verbose) message(sprintf("    Wrote all-but-one results to %s", pheno_partition))
  }

  return(invisible(NULL))
}


# =========================================================================
# STEPWISE CONDITIONING
# =========================================================================

#' Run stepwise conditioning for a phenotype
#'
#' @param results_step0 Data frame of marginal association results (step 0)
#' @param bigsnp bigSNP object
#' @param y Numeric phenotype vector
#' @param snp_indices Integer vector of cis-SNP column indices
#' @param cis_snps_pheno Character vector of cis-SNP names
#' @param design_base Data frame of covariates
#' @param ind.row.snp Integer vector of row indices for samples in genotype FBM
#' @param pval_threshold P-value threshold for stepwise conditioning
#' @param max_steps Maximum number of conditioning steps (default 5)
#' @param ncores Number of cores
#' @param pheno Phenotype name (used in warning messages)
#' @param verbose Logical; print progress messages (default FALSE)
#'
#' @return List with elements: stepwise_tables, conditioning_snps
#' @keywords internal
run_stepwise <- function(results_step0, bigsnp, y, snp_indices,
                         cis_snps_pheno, design_base, ind.row.snp,
                         pval_threshold, max_steps = 5,
                         ncores, pheno = NULL, verbose = FALSE) {

  stepwise_tables <- list(results_step0)
  conditioning_snps <- character()

  # Check step 0 lead SNP
  if (all(is.na(results_step0$pvalue))) {
    warning("No valid SNP p-values in the marginal results; stopping stepwise conditioning")
    return(list(stepwise_tables = stepwise_tables,
                conditioning_snps = conditioning_snps))
  }
  lead <- results_step0[which.min(results_step0$pvalue), ]

  if (lead$pvalue >= pval_threshold) {
    return(list(stepwise_tables = stepwise_tables,
                conditioning_snps = conditioning_snps))
  }

  if (verbose) message(sprintf("  Step 0: Lead SNP %s passes (p = %.2e)",
                               lead$snp, lead$pvalue))

  conditioning_snps <- lead$snp
  step <- 1

  while (TRUE) {

    if (step > max_steps) {
      pheno_label <- if (!is.null(pheno)) sprintf(" for %s", pheno) else ""
      warning(sprintf("max_steps (%d) reached%s; stopping stepwise conditioning",
                      max_steps, pheno_label))
      break
    }

    results_step <- test_snps_with_indices(
      bigsnp           = bigsnp,
      y                = y,
      snp_indices      = snp_indices,
      snp_names        = cis_snps_pheno,
      design_base      = design_base,
      ind.row          = ind.row.snp,
      snp_conditioning = conditioning_snps,
      ncores           = ncores
    )
    results_step$step <- step
    results_step$conditioning_snps <- paste(conditioning_snps, collapse = ";")
    results_step <- results_step[, c("step", "conditioning_snps",
                                     setdiff(names(results_step),
                                             c("step", "conditioning_snps")))]

    if (all(is.na(results_step$pvalue))) {
      warning("No valid SNP p-values after conditioning; stopping stepwise conditioning")
      break
    }
    new_lead <- results_step[which.min(results_step$pvalue), ]

    if (new_lead$pvalue < pval_threshold) {
      if (verbose) message(sprintf("    Step %d: New lead SNP %s passes (p = %.2e)",
                                   step, new_lead$snp, new_lead$pvalue))
      stepwise_tables[[length(stepwise_tables) + 1]] <- results_step
      conditioning_snps <- c(conditioning_snps, new_lead$snp)
      step <- step + 1
    } else {
      if (verbose) message(sprintf("    Step %d: Stopping (min p = %.2e)",
                                   step, new_lead$pvalue))
      break
    }
  }

  return(list(stepwise_tables = stepwise_tables,
              conditioning_snps = conditioning_snps))
}


# =========================================================================
# ALL-BUT-ONE CONDITIONING
# =========================================================================

#' Run all-but-one conditioning for a phenotype
#'
#' @param conditioning_snps Character vector of independent SNP names
#' @param stepwise_tables List of data frames from stepwise conditioning
#' @param bigsnp bigSNP object
#' @param y Numeric phenotype vector
#' @param snp_indices Integer vector of cis-SNP column indices
#' @param cis_snps_pheno Character vector of cis-SNP names
#' @param design_base Data frame of covariates
#' @param ind.row.snp Integer vector of row indices for samples in genotype FBM
#' @param ncores Number of cores
#' @param verbose Logical; print progress messages (default FALSE)
#'
#' @return List of data frames with all-but-one results
#' @keywords internal
run_allbutone <- function(conditioning_snps, stepwise_tables, bigsnp, y,
                          snp_indices, cis_snps_pheno, design_base,
                          ind.row.snp, ncores, verbose = FALSE) {

  if (verbose) message(sprintf("  Running all-but-one conditioning for %d SNPs",
                               length(conditioning_snps)))

  allbutone_tables <- list()

  for (i in seq_along(conditioning_snps)) {

    snps_condition_on <- conditioning_snps[-i]

    if (i == length(conditioning_snps)) {

      # Last independent SNP: reuse results from the final passing stepwise step.
      # After the run_stepwise fix, stepwise_tables contains only results from
      # passing conditioning steps, so the last entry corresponds to the step
      # conditioned on conditioning_snps[-last], which is exactly what we need here.
      result <- stepwise_tables[[length(stepwise_tables)]]
      result$indep <- i
      result$conditioning_snps <- paste(snps_condition_on, collapse = ";")
      result <- result[, c("snp", "beta", "se", "t_stat", "pvalue", "fdr",
                           "indep", "conditioning_snps")]

    } else {

      result <- test_snps_with_indices(
        bigsnp           = bigsnp,
        y                = y,
        snp_indices      = snp_indices,
        snp_names        = cis_snps_pheno,
        design_base      = design_base,
        ind.row          = ind.row.snp,
        snp_conditioning = snps_condition_on,
        ncores           = ncores
      )
      result$indep <- i
      result$conditioning_snps <- paste(snps_condition_on, collapse = ";")
      result <- result[, c("snp", "beta", "se", "t_stat", "pvalue", "fdr",
                           "indep", "conditioning_snps")]
    }

    allbutone_tables[[length(allbutone_tables) + 1]] <- result
  }

  return(allbutone_tables)
}


# =========================================================================
# HELPER FUNCTION: Test SNPs with indices
# =========================================================================

#' Test SNPs with given column indices using univariate linear regression
#'
#' @param bigsnp bigSNP object with \code{$genotypes} (FBM) and \code{$map}
#' @param y Numeric phenotype vector (length = length(ind.row))
#' @param snp_indices Integer vector of column indices into the genotype FBM
#' @param snp_names Character vector of SNP names (same length as snp_indices)
#' @param design_base Data frame of covariates (row names = sample IDs)
#' @param ind.row Integer vector of row indices for samples in the genotype FBM
#' @param snp_conditioning Character vector of SNP names to condition on (default NULL)
#' @param ncores Number of cores for parallel computation (default 1)
#'
#' @return Data frame with columns: snp, beta, se, t_stat, pvalue, fdr.
#'   Statistics for SNPs already included in \code{snp_conditioning} are
#'   \code{NA}, because their effects are not identifiable.
#' @export
test_snps_with_indices <- function(bigsnp, y, snp_indices, snp_names,
                                   design_base, ind.row,
                                   snp_conditioning = NULL,
                                   ncores = 1) {

  # Augment covariates with conditioning SNPs if provided
  if (!is.null(snp_conditioning) && length(snp_conditioning) > 0) {
    covar_df <- add_snps_to_covariates(
      bigsnp    = bigsnp,
      snp_names = snp_conditioning,
      covar_df  = design_base
    )
  } else {
    covar_df <- design_base
  }

  fit <- bigstatsr::big_univLinReg(
    X           = bigsnp$genotypes,
    y.train     = y,
    ind.train   = ind.row,
    ind.col     = snp_indices,
    covar.train = bigstatsr::covar_from_df(covar_df),
    ncores      = ncores
  )

  conditioned <- snp_names %in% snp_conditioning
  fit$estim[conditioned] <- NA_real_
  fit$std.err[conditioned] <- NA_real_
  fit$score[conditioned] <- NA_real_
  pvals <- stats::predict(fit, log10 = FALSE)
  pvals[conditioned] <- NA_real_
  BHfdr <- stats::p.adjust(pvals, "BH")

  data.frame(
    snp    = snp_names,
    beta   = fit$estim,
    se     = fit$std.err,
    t_stat = fit$score,
    pvalue = pvals,
    fdr    = BHfdr,
    stringsAsFactors = FALSE
  )
}
