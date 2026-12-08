# Joint cis interaction regression follows tensorQTL v1.0.10 core.py and cis.py.
# Copyright and BSD-3-Clause terms are in inst/licenses/tensorqtl-BSD-3-Clause.txt.

# Screen the small, column-scaled Gram matrices in a single CPU batch.
# Confirm suspicious fits on the projected design itself, since forming the
# Gram matrix squares the condition number.
torchqtl_interaction_rank_deficient <- function(X, gram, candidates, dtype) {
  if (!length(candidates)) return(integer())
  scaled <- gram[candidates, , , drop = FALSE]$to(dtype = torch::torch_float64())
  D <- scaled$size(2L)
  norms <- scaled$diagonal(dim1 = 2L, dim2 = 3L)$sqrt()
  eigenvalues <- torch::linalg_eigvalsh(scaled / (norms$unsqueeze(2L) * norms$unsqueeze(3L)))
  suspect <- which(as.logical(as.array(eigenvalues[, 1L] <= 1e-5 * eigenvalues[, D])))
  if (!length(suspect)) return(integer())
  design <- X[candidates[suspect], , , drop = FALSE]$cpu()$to(dtype = torch::torch_float64())
  norms <- design$pow(2)$sum(dim = 2L, keepdim = TRUE)$sqrt()
  sigma <- torch::linalg_svdvals(design / norms)
  deficient <- as.logical(as.array(sigma[, D] <= torchqtl_sd_floor(dtype) * sigma[, 1L]))
  candidates[suspect[deficient]]
}

torchqtl_interaction_nominal <- function(G, Y, exposure, covariates = NULL,
                                         dtype = "float32", device = "cpu", residualizer = NULL) {
  device <- torchqtl_device(device, dtype)
  G <- torchqtl_dense_matrix(G, "G")
  Y <- torchqtl_dense_matrix(Y, "Y")
  exposure <- torchqtl_dense_matrix(exposure, "exposure")
  if (ncol(G) != ncol(Y) || nrow(exposure) != ncol(G)) stop("interaction inputs must share aligned samples")
  if (is.null(residualizer)) {
    residualizer <- torchqtl_residualizer(covariates, ncol(G), dtype, device, column_major = TRUE)
  } else if (!is.null(covariates) || !inherits(residualizer, "torchqtl_residualizer")) {
    stop("supply either covariates or a prepared interaction projection")
  }
  if (residualizer$n_samples != ncol(G) || residualizer$dtype != dtype ||
      !identical(residualizer$device, device)) stop("inconsistent interaction projection")
  J <- ncol(exposure)
  df <- residualizer$df - 2L * J
  if (df <= 0L) stop("interaction terms leave no residual association degrees of freedom")
  V <- nrow(G)
  S <- ncol(G)
  P <- nrow(Y)
  D <- 1L + 2L * J
  names <- colnames(exposure)
  if (is.null(names)) names <- paste0("exposure", seq_len(J))
  host_operations <- "interaction_rank_screen:cpu"
  status <- torchqtl_fit_status
  result <- torch::with_no_grad({
    g <- torch::torch_tensor(G, dtype = residualizer$tensor_dtype, device = device)
    e <- torch::torch_tensor(t(exposure), dtype = residualizer$tensor_dtype, device = device)$t()
    y <- torch::torch_tensor(Y, dtype = residualizer$tensor_dtype, device = device)
    # calculate_interaction_nominal centers the rows first. Its subsequent
    # Residualizer.transform(center=False) centers them again only for the
    # projection. Preserve that order of operations in float32.
    project <- function(centered) {
      if (residualizer$n_covariates == 0L) return(centered)
      for_projection <- centered - centered$mean(dim = 2L, keepdim = TRUE)
      centered - for_projection$matmul(residualizer$Q)$matmul(residualizer$Q$t())
    }
    g_centered <- g - g$mean(dim = 2L, keepdim = TRUE)
    e_centered <- e - e$mean(dim = 1L)
    g0 <- project(g_centered)
    e0 <- project(e_centered$t())$t()
    y0 <- project(y - y$mean(dim = 2L, keepdim = TRUE))
    # Products precede centering and projection, following the joint model.
    products <- g$unsqueeze(3L) * e$unsqueeze(1L)
    products <- products - products$mean(dim = 2L, keepdim = TRUE)
    raw_norms <- torch::torch_cat(list(
      g_centered$pow(2)$sum(dim = 2L, keepdim = TRUE),
      e_centered$pow(2)$sum(dim = 1L, keepdim = TRUE)$expand(c(V, J)),
      products$pow(2)$sum(dim = 2L)
    ), dim = 2L)
    if (residualizer$n_covariates > 0L) {
      for (j in seq_len(J)) products[, , j] <- project(products[, , j, drop = FALSE]$squeeze(3L))
    }
    X <- torch::torch_cat(list(g0$unsqueeze(3L), e0$unsqueeze(1L)$expand(c(V, S, J)), products), dim = 3L)
    Xt <- X$transpose(2L, 3L)
    gram <- Xt$matmul(X)
    host_gram <- gram$cpu()
    host_norms <- raw_norms$cpu()
    projected_norms <- host_gram$diagonal(dim1 = 2L, dim2 = 3L)
    estimable <- torchqtl_residual_valid(host_norms, projected_norms, dtype)
    finite <- as.logical(as.array(torch::torch_isfinite(host_gram)$all(dim = 3L)$all(dim = 2L))) &
      as.logical(as.array(torch::torch_isfinite(host_norms)$all(dim = 2L)))
    fit_status <- rep(status[["ok"]], V)
    fit_status[!finite] <- status[["numerical_failure"]]
    fit_status[finite & !as.logical(as.array(estimable$all(dim = 2L)))] <- status[["rank_deficient"]]
    fit_status[finite & !as.logical(as.array(estimable[, 1L]))] <- status[["aliased_snp"]]
    eligible <- which(fit_status == status[["ok"]])
    fit_status[torchqtl_interaction_rank_deficient(X, host_gram, eligible, dtype)] <- status[["rank_deficient"]]

    # Supply harmless matrices for rejected variants so the batched solve keeps
    # row identities. Their coefficients are masked before returning.
    rejected <- which(fit_status != status[["ok"]])
    if (length(rejected)) gram[rejected, , ] <- torch::torch_eye(D, dtype = residualizer$tensor_dtype, device = device)
    invert <- function(A) torch::linalg_inv_ex(A, check_errors = FALSE)
    inverse <- tryCatch(invert(gram), error = function(error) {
      if (device != "mps" || !grepl("not implemented|not supported|unsupported", conditionMessage(error), ignore.case = TRUE)) stop(error)
      host_operations <<- c(host_operations, "interaction_inverse:cpu")
      answer <- invert(gram$cpu())
      list(answer[[1L]]$to(device = device), answer[[2L]])
    })
    failure <- as.numeric(as.array(inverse[[2L]]$cpu())) != 0
    fit_status[failure & fit_status == status[["ok"]]] <- status[["numerical_failure"]]
    inv <- inverse[[1L]]
    response <- y0$t()$unsqueeze(1L)$expand(c(V, S, P))
    coefficients <- inv$matmul(Xt)$matmul(response)
    residuals <- X$matmul(coefficients) - response
    rss <- residuals$pow(2)$sum(dim = 2L)
    diagonal <- inv$diagonal(offset = 0L, dim1 = 2L, dim2 = 3L)
    se <- (diagonal$unsqueeze(3L) * rss$unsqueeze(2L) / df)$sqrt()
    # Upstream calculates this ratio in double and stores t as float32.
    # MPS cannot execute double, so the ratio there is performed on the host.
    b <- as.array(coefficients$cpu())
    errors <- as.array(se$cpu())
    y_ok <- torchqtl_residual_valid(y$var(dim = 2L), y0$var(dim = 2L), dtype)
    list(beta = b, se = errors, fit_status = fit_status,
         valid_phenotype = as.logical(as.array(y_ok$cpu())))
  })
  dim(result$beta) <- c(V, D, P)
  dim(result$se) <- c(V, D, P)
  fit_status <- matrix(result$fit_status, nrow = V, ncol = P)
  fit_status[, !result$valid_phenotype] <- status[["no_residual_phenotype"]]
  bad <- apply(!is.finite(result$beta) | !is.finite(result$se), c(1L, 3L), any)
  fit_status[bad & fit_status == status[["ok"]]] <- status[["numerical_failure"]]
  result$valid_phenotype <- NULL
  result$t_stat <- result$beta / result$se
  if (dtype == "float32") {
    result$t_stat <- as.array(torch::torch_tensor(result$t_stat, dtype = torch::torch_float32()))
  }
  bad_t <- apply(is.na(result$t_stat), c(1L, 3L), any)
  fit_status[bad_t & fit_status == status[["ok"]]] <- status[["numerical_failure"]]
  result$fit_status <- fit_status
  result$pvalue <- 2 * stats::pt(abs(result$t_stat), df = df, lower.tail = FALSE)
  labels <- c("genotype", paste0("exposure:", names), paste0("interaction:", names))
  invalid <- array(fit_status != status[["ok"]], dim = c(V, 1L, P))[, rep(1L, D), , drop = FALSE]
  for (name in c("beta", "se", "t_stat", "pvalue")) {
    dim(result[[name]]) <- c(V, D, P)
    dimnames(result[[name]]) <- list(rownames(G), labels, rownames(Y))
    result[[name]][invalid] <- NA_real_
  }
  c(result, list(df = df, host_operations = unique(host_operations)))
}

# Align exposures by sample ID before creating tensors. A vector represents a
# single exposure; matrix columns name the jointly fitted exposures.
torchqtl_exposure <- function(exposure, sample_ids) {
  if (is.numeric(exposure) && is.null(dim(exposure))) {
    if (is.null(names(exposure))) stop("exposure vector needs sample IDs as names")
    exposure <- matrix(exposure, ncol = 1L, dimnames = list(names(exposure), "exposure"))
  }
  if (!is.matrix(exposure) || !is.numeric(exposure) || !ncol(exposure) || any(!is.finite(exposure))) {
    stop("exposure must be a finite named numeric vector or sample-by-exposure matrix")
  }
  ids <- fastqtl_ids(rownames(exposure), nrow(exposure), "exposure sample IDs")
  columns <- fastqtl_ids(colnames(exposure), ncol(exposure), "exposure names")
  exposure <- exposure[fastqtl_match(sample_ids, ids, "exposure samples"), , drop = FALSE]
  colnames(exposure) <- columns
  exposure
}

torchqtl_interaction_tile <- function(input, i, offset, limit, opt, candidates, projection, exposure, half, do_rint) {
  J <- ncol(exposure)
  tile <- torchqtl_read_tile(input, i, offset, limit, opt$block_bytes, candidates = candidates)
  if (!nrow(tile$G)) return(list(next_offset = tile$next_offset, G = tile$G, fit = NULL))
  G <- torchqtl_impute_tile(tile, opt$dtype, opt$device)
  # Evaluate the upstream half-sample allele gate in the inference dtype.
  constant <- apply(G, 1L, function(g) all(g == 0) || all(g == 1) || all(g == 2))
  keep <- !constant
  if (J == 1L && opt$maf_threshold_interaction > 0) {
    tensor <- torch::torch_tensor(G, dtype = projection$tensor_dtype, device = opt$device)
    for (group in list(which(half), which(!half))) {
      af <- as.numeric(as.array((tensor[, group, drop = FALSE]$sum(dim = 2L) / (2 * length(group)))$cpu()))
      keep <- keep & pmin(af, 1 - af) >= opt$maf_threshold_interaction - 1e-7
    }
  }
  G <- G[keep, , drop = FALSE]
  if (!nrow(G)) return(list(next_offset = tile$next_offset, G = G, fit = NULL))
  y <- tile$Y
  if (do_rint) y[] <- rint(as.numeric(y))
  fit <- tryCatch(torchqtl_interaction_nominal(G, y, exposure, dtype = opt$dtype,
                           device = opt$device, residualizer = projection), error = function(error) {
    stop("interaction fit for ", input$phenotype_ids[i], ": ", conditionMessage(error), call. = FALSE)
  })
  list(next_offset = tile$next_offset, G = G, fit = fit)
}


torchqtl_interaction_template <- function() {
  data.frame(pheno = character(), chromosome = character(), snp = character(),
             term = character(), exposure = character(), beta = double(), se = double(),
             t_stat = double(), pvalue = double(), df = integer(), step = integer(),
             analysis = character(), indep = integer(), conditioning_snps = character(),
             fit_status = integer(), stringsAsFactors = FALSE)
}

torchqtl_interaction <- function(bigpheno, bigsnp, pheno_coord, design, cis_window,
                                 do_rint, min_snps, output_dir, verbose, options) {
  defaults <- list(exposure = NULL, device = "cpu", dtype = "float32", block_variants = 128L,
                    block_bytes = 64 * 1024^2, maf_threshold_interaction = 0.05, paired_covariates = NULL)
  if (!is.list(options) || length(names(options)) != length(options) || anyDuplicated(names(options)) ||
      any(!names(options) %in% names(defaults))) stop("Invalid interaction torch_args")
  defaults[names(options)] <- options
  opt <- defaults
  opt$dtype <- match.arg(opt$dtype, c("float32", "float64"))
  opt$device <- torchqtl_device(opt$device, opt$dtype)
  fastqtl_scalar(opt$block_variants, "block_variants", 1, integer = TRUE)
  fastqtl_scalar(opt$block_bytes, "block_bytes", 1)
  fastqtl_scalar(opt$maf_threshold_interaction, "maf_threshold_interaction", 0, maximum = 0.5)
  fastqtl_scalar(min_snps, "min_snps", 1, integer = TRUE)
  if (!is.logical(do_rint) || length(do_rint) != 1L || is.na(do_rint)) stop("Invalid do_rint")
  input <- torchqtl_prepare_input(bigpheno, bigsnp, pheno_coord, design, cis_window, opt$paired_covariates)
  exposure <- torchqtl_exposure(opt$exposure, input$sample_ids)
  J <- ncol(exposure)
  combined <- cbind(1, input$C, exposure)
  if (qr(combined)$rank != ncol(combined)) stop("exposures and base covariates must form a full-rank design")
  projection <- torchqtl_residualizer(input$C, length(input$sample_ids), opt$dtype, opt$device, column_major = TRUE)
  base_df <- projection$df - 2L * J
  df <- base_df
  if (length(input$paired$phenotypes)) {
    df <- stats::setNames(base_df - as.integer(!is.na(input$paired$columns)), input$phenotype_ids)
  }
  if (any(df <= 0L)) stop("interaction terms leave no residual association degrees of freedom")
  qr_device <- projection$qr_device
  half <- rep(TRUE, nrow(exposure))
  half[order(exposure[, 1L], method = "radix")[seq_len(nrow(exposure) %/% 2L)]] <- FALSE
  # Host decoding, raw products, projected products, X and solver buffers all
  # contribute. Q, exposure and one phenotype stay resident outside this bound.
  bytes_per_variant <- 128 * length(input$sample_ids) * (1 + 2 * J) + 32 * (1 + 2 * J)^2
  tile_limit <- min(opt$block_variants, floor(opt$block_bytes / bytes_per_variant))
  if (tile_limit < 1L) stop("block_bytes cannot hold one interaction variant")
  output <- torchqtl_output_open(output_dir)
  if (!is.null(output)) on.exit(unlink(output$staging, recursive = TRUE), add = TRUE)
  rows <- list()
  leads <- list()
  operations <- character()
  retries <- 0L
  for (i in seq_along(input$phenotype_ids)) {
    if (verbose) message("Torch interaction scan: ", input$phenotype_ids[i])
    C <- torchqtl_phenotype_design(input, i)
    model <- projection
    if (ncol(C) != ncol(input$C)) {
      combined <- cbind(1, C, exposure)
      if (qr(combined)$rank != ncol(combined))
        stop("Exposures and paired design must be full rank for phenotype ", input$phenotype_ids[i])
      model <- torchqtl_residualizer(C, length(input$sample_ids), opt$dtype, opt$device, column_major = TRUE)
      qr_device <- unique(c(qr_device, model$qr_device))
    }
    model_df <- model$df - 2L * J
    candidates <- torchqtl_window_indices(input, i)
    offset <- 1L
    best <- -Inf
    lead <- NULL
    tested <- 0L
    while (length(candidates) >= min_snps && offset <= length(candidates)) {
      attempt <- torchqtl_retry_tile(function(limit) {
        torchqtl_interaction_tile(input, i, offset, limit, opt, candidates, model, exposure, half, do_rint)
      }, tile_limit)
      tile_limit <- attempt$limit
      retries <- retries + attempt$retries
      tile <- attempt$value
      offset <- tile$next_offset
      if (is.null(tile$fit)) next
      G <- tile$G
      fit <- tile$fit
      operations <- unique(c(operations, fit$host_operations))
      terms <- c("genotype", rep("exposure", J), rep("interaction", J))
      exposures <- c(NA_character_, colnames(exposure), colnames(exposure))
      batch <- data.frame(pheno = input$phenotype_ids[i], chromosome = input$chromosomes[i],
                           snp = rep(rownames(G), each = 1 + 2 * J),
                           term = rep(terms, times = nrow(G)), exposure = rep(exposures, times = nrow(G)),
                           beta = as.numeric(t(fit$beta[, , 1L, drop = TRUE])),
                           se = as.numeric(t(fit$se[, , 1L, drop = TRUE])),
                           t_stat = as.numeric(t(fit$t_stat[, , 1L, drop = TRUE])),
                           pvalue = as.numeric(t(fit$pvalue[, , 1L, drop = TRUE])),
                           df = as.integer(model_df), step = 0L, analysis = "interaction", indep = NA_integer_,
                           conditioning_snps = "", fit_status = rep(as.integer(fit$fit_status[, 1L]), each = 1L + 2L * J),
                           stringsAsFactors = FALSE)
      score <- apply(abs(fit$t_stat[, seq.int(2L + J, 1L + 2L * J), 1L, drop = FALSE]), 1L, max)
      tested <- tested + sum(!is.na(score))
      winner <- which.max(score)
      if (length(winner) && score[winner] > best) {
        best <- score[winner]
        product <- which.max(abs(fit$t_stat[winner, seq.int(2L + J, 1L + 2L * J), 1L]))
        lead <- batch[(winner - 1L) * (1L + 2L * J) + 1L + J + product, , drop = FALSE]
      }
      if (is.null(output)) rows[[length(rows) + 1L]] <- batch else
        fastqtl_output_write_batch(output, input$chromosomes[i], 0L, batch, "interaction")
    }
    if (is.null(lead)) {
      lead <- torchqtl_interaction_template()[NA_integer_, , drop = FALSE]
      lead$pheno <- input$phenotype_ids[i]
      lead$chromosome <- input$chromosomes[i]
      lead$df <- as.integer(model_df)
    }
    lead$n_cis <- length(candidates)
    lead$n_tested <- tested
    lead$status <- if (length(candidates) < min_snps) "insufficient_cis" else if (!tested) "no_valid_variants" else "ok"
    leads[[i]] <- lead
  }
  lead <- if (length(leads)) do.call(rbind, leads) else transform(torchqtl_interaction_template(),
                    n_cis = integer(), n_tested = integer(), status = character())
  rownames(lead) <- NULL
  if (!is.null(output)) arrow::write_parquet(lead, file.path(output$path, "lead.parquet"))
  tables <- torchqtl_output_finish(output, list(interaction = rows),
                                  list(interaction = torchqtl_interaction_template()))
  c(tables, list(lead = lead, metadata = list(engine = "torch", mode = "interaction", device = opt$device,
       dtype = opt$dtype, qr_device = qr_device, df = df, paired_phenotypes = input$paired$phenotypes, exposure_names = colnames(exposure),
       maf_threshold_interaction = opt$maf_threshold_interaction,
       host_operations = unique(c(paste0("qr:", qr_device), "tstat:cpu", "pvalue:cpu", operations)),
       memory_retries = retries, block_variants = as.integer(tile_limit), sample_ids = input$sample_ids)))
}
