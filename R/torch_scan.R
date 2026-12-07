# Nominal workflow shared by the public marginal and high-level wrappers.
torchqtl_scan <- function(bigpheno, bigsnp, pheno_coord, design, cis_window,
                          do_rint, min_snps, output_dir, verbose, options) {
  defaults <- list(block_variants = 128L, block_bytes = 64 * 1024^2, dtype = "float32",
                   device = "cpu", paired_covariates = NULL)
  if (!is.list(options) || length(names(options)) != length(options) ||
      anyDuplicated(names(options)) || any(!names(options) %in% names(defaults))) {
    stop("Unknown, duplicated or unnamed torch nominal option")
  }
  defaults[names(options)] <- options
  dtype <- match.arg(defaults$dtype, c("float32", "float64"))
  device <- torchqtl_device(defaults$device, dtype)
  fastqtl_scalar(defaults$block_variants, "block_variants", 1, integer = TRUE)
  fastqtl_scalar(defaults$block_bytes, "block_bytes", 1)
  fastqtl_scalar(min_snps, "min_snps", 1, integer = TRUE)
  if (!is.logical(do_rint) || length(do_rint) != 1L || is.na(do_rint)) stop("Invalid do_rint")
  input <- torchqtl_prepare_input(bigpheno, bigsnp, pheno_coord, design, cis_window, defaults$paired_covariates)
  projection <- torchqtl_residualizer(input$C, length(input$sample_ids), dtype, device)
  df <- projection$df
  if (length(input$paired$phenotypes)) {
    df <- stats::setNames(df - as.integer(!is.na(input$paired$columns)), input$phenotype_ids)
  }
  qr_device <- projection$qr_device
  # Include decoded host doubles, inference copies, normalized tensors and
  # regression output. Resident covariates and Arrow output are separate.
  variant_limit <- min(defaults$block_variants,
                        floor(defaults$block_bytes / (256 * length(input$sample_ids))))
  if (variant_limit < 1L) stop("block_bytes cannot hold one nominal variant")
  memory_retries <- 0L
  output <- torchqtl_output_open(output_dir)
  if (!is.null(output)) on.exit(unlink(output$staging, recursive = TRUE), add = TRUE)
  rows <- list()
  leads <- list()
  for (i in seq_along(input$phenotype_ids)) {
    gene <- input$phenotype_ids[i]
    chr <- input$chromosomes[i]
    candidates <- torchqtl_window_indices(input, i)
    if (verbose) message("Torch nominal scan: ", gene)
    C <- torchqtl_phenotype_design(input, i)
    paired_qr <- torchqtl_paired_qr(input, i, C)
    model <- projection
    if (!is.null(paired_qr)) {
      model <- torchqtl_residualizer(C, length(input$sample_ids), dtype, device)
      qr_device <- unique(c(qr_device, model$qr_device))
    }
    best <- NULL
    best_r <- -Inf
    tested <- 0L
    offset <- 1L
    y <- NULL
    while (length(candidates) >= min_snps && offset <= length(candidates)) {
      attempt <- torchqtl_retry_tile(function(limit) {
        tile <- torchqtl_read_tile(input, i, offset, limit,
                                   defaults$block_bytes, candidates = candidates)
        if (!nrow(tile$G)) return(list(tile = tile))
        tile_y <- if (is.null(y)) tile$Y else y
        if (is.null(y) && do_rint) tile_y[] <- rint(as.numeric(tile_y))
        G <- torchqtl_impute_tile(tile, dtype, device)
        if (!is.null(paired_qr)) {
          G[!torchqtl_paired_estimable(G, paired_qr), ] <- 0
          if (is.null(y) && !torchqtl_paired_estimable(tile_y, paired_qr)) tile_y[] <- 0
        }
        fit <- torchqtl_nominal(G, tile_y, dtype = dtype, device = device, residualizer = model)
        list(tile = tile, G = G, y = tile_y, fit = fit)
      }, variant_limit)
      variant_limit <- attempt$limit
      memory_retries <- memory_retries + attempt$retries
      tile <- attempt$value$tile
      offset <- tile$next_offset
      if (!nrow(tile$G)) next
      y <- attempt$value$y
      G <- attempt$value$G
      fit <- attempt$value$fit
      batch <- data.frame(pheno = gene, chromosome = chr, snp = rownames(G),
                          beta = as.numeric(fit$beta), se = as.numeric(fit$se),
                          t_stat = as.numeric(fit$t_stat), pvalue = as.numeric(fit$pvalue),
                          step = 0L, analysis = "marginal", indep = NA_integer_,
                          conditioning_snps = "", stringsAsFactors = FALSE)
      if (is.null(output)) rows[[length(rows) + 1L]] <- batch else {
        fastqtl_output_write_batch(output, chr, 0L, batch, "marginal")
      }
      score <- abs(as.numeric(fit$cor))
      tested <- tested + sum(is.finite(score))
      j <- which.max(score)
      if (length(j) && score[j] > best_r) {
        best_r <- score[j]
        best <- list(lead = 1L, column = tile$variant_indices[j], beta = batch$beta[j],
                     se = batch$se[j], p = batch$pvalue[j])
      }
    }
    status <- if (length(candidates) < min_snps) "insufficient_cis" else if (!tested) "no_valid_variants" else "ok"
    best$n_tested <- tested
    leads[[i]] <- fastqtl_lead(gene, chr, 0L, NA_integer_, best, input$variant_ids,
                               bigsnp$map, length(candidates), status = status, permutation = FALSE)
  }
  lead <- if (length(leads)) do.call(rbind, leads) else
    fastqtl_lead(character(), character(), integer(), integer(), permutation = FALSE)
  if (!is.null(output)) arrow::write_parquet(lead, file.path(output$path, "lead.parquet"))
  tables <- torchqtl_output_finish(output, list(marginal = rows),
                                  list(marginal = fastqtl_nominal_template(FALSE, TRUE)))
  c(tables, list(lead = lead, metadata = list(engine = "torch", mode = "nominal", device = device, dtype = dtype,
       qr_device = qr_device, memory_retries = memory_retries, block_variants = variant_limit,
       do_rint = do_rint, min_snps = min_snps, sample_ids = input$sample_ids, df = df, paired_phenotypes = input$paired$phenotypes)))

}

# Preserve the inference dtype during the upstream sentinel-sum imputation.
torchqtl_impute_tile <- function(tile, dtype, device = "cpu") {
  tensor_dtype <- if (dtype == "float32") torch::torch_float32() else torch::torch_float64()
  G <- tile$G
  if (any(tile$missing_mask)) {
    # Repeat upstream's sentinel-sum imputation in the inference dtype.
    G[tile$missing_mask] <- -9
    g <- torch::torch_tensor(G, dtype = tensor_dtype, device = device)
    count <- rowSums(tile$missing_mask)
    b <- torch::torch_tensor(count, dtype = tensor_dtype, device = device)
    mu <- as.numeric(as.array(((g$sum(dim = 2L) + 9 * b) / (ncol(G) - b))$cpu()))
    G[tile$missing_mask] <- mu[row(G)[tile$missing_mask]]
  }
  G
}
