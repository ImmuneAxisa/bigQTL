# Statistical operations adapted from tensorQTL v1.0.10 core.py and cis.py.
# Copyright and BSD-3-Clause terms are in inst/licenses/tensorqtl-BSD-3-Clause.txt.
# Dense, row-oriented kernels for the optional torch engine. These helpers take
# already aligned and imputed matrices. They do not transform phenotype values.
# Rows of G and Y are variants and phenotypes, respectively.

torchqtl_dense_matrix <- function(x, name) {
  if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x))) {
    stop(name, " must be a finite numeric matrix", call. = FALSE)
  }
  if (any(dim(x) == 0L)) stop(name, " must have nonzero dimensions", call. = FALSE)
  x
}

# Construct one reusable covariate projection for a fitted model. The covariate
# matrix contains raw numeric columns and excludes the intercept. As in
# tensorQTL, centering accounts for the intercept and df also reserves the SNP.
torchqtl_residualizer <- function(covariates, n_samples, dtype = "float32",
                                    device = "cpu", column_major = FALSE) {
  if (!requireNamespace("torch", quietly = TRUE)) {
    stop("the torch package is required for the torch engine", call. = FALSE)
  }
  dtype <- match.arg(dtype, c("float32", "float64"))
  device <- torchqtl_device(device, dtype)
  if (length(n_samples) != 1L || !is.finite(n_samples) ||
      n_samples < 3L || n_samples != as.integer(n_samples)) {
    stop("n_samples must be an integer of at least three", call. = FALSE)
  }
  if (is.null(covariates)) covariates <- matrix(numeric(), n_samples, 0L)
  if (!is.matrix(covariates) || !is.numeric(covariates) ||
      nrow(covariates) != n_samples || any(!is.finite(covariates))) {
    stop("covariates must be a finite samples-by-covariates numeric matrix", call. = FALSE)
  }
  n_covariates <- ncol(covariates)
  df <- n_samples - 2L - n_covariates
  if (df <= 0L) stop("covariates leave no residual association degrees of freedom", call. = FALSE)
  if (n_covariates > 0L) {
    centered <- sweep(covariates, 2L, colMeans(covariates), "-")
    scales <- sqrt(colSums(centered^2))
    if (any(scales == 0) ||
        qr(sweep(centered, 2L, scales, "/"), tol = 1e-10)$rank != n_covariates) {
      stop("centered covariates must have full column rank; omit the intercept", call. = FALSE)
    }
  }
  tensor_dtype <- if (dtype == "float32") torch::torch_float32() else torch::torch_float64()
  # MPS lacks reduced QR. Build the small basis explicitly on CPU and transfer
  # it once, recording the host boundary for run metadata.
  qr_device <- if (device == "mps" && n_covariates > 0L) "cpu" else device
  projection <- torch::with_no_grad({
    # The interaction reference reads pandas covariates in column-major order.
    # Preserve that stride for the float32 reduction before QR.
    C <- if (column_major && n_covariates > 0L) {
      torch::torch_tensor(t(covariates), dtype = tensor_dtype, device = qr_device)$t()
    } else {
      torch::torch_tensor(covariates, dtype = tensor_dtype, device = qr_device)
    }
    if (n_covariates == 0L) {
      C
    } else {
      torch::linalg_qr(C - C$mean(dim = 1L, keepdim = TRUE), mode = "reduced")[[1L]]$to(device = device)
    }
  })
  structure(list(Q = projection, df = df, n_samples = n_samples, n_covariates = n_covariates,
                 dtype = dtype, tensor_dtype = tensor_dtype, device = device, qr_device = qr_device),
            class = "torchqtl_residualizer")
}

# M is a tensor with observations in columns. A second centering below matches
# core.calculate_corr's center_normalize after residualization.
torchqtl_residualize <- function(M, residualizer) {
  centered <- M - M$mean(dim = 2L, keepdim = TRUE)
  if (residualizer$n_covariates == 0L) return(centered)
  centered - centered$matmul(residualizer$Q)$matmul(residualizer$Q$t())
}

torchqtl_nominal <- function(G, Y, covariates = NULL, dtype = "float32", device = "cpu",
                             residualizer = NULL) {
  device <- torchqtl_device(device, dtype)
  G <- torchqtl_dense_matrix(G, "G")
  Y <- torchqtl_dense_matrix(Y, "Y")
  if (ncol(G) != ncol(Y)) stop("G and Y must have the same sample columns", call. = FALSE)
  if (is.null(residualizer)) {
    residualizer <- torchqtl_residualizer(covariates, ncol(G), dtype, device)
  } else {
    if (!is.null(covariates)) {
      stop("supply covariates or a prepared residualizer, not both", call. = FALSE)
    }
    if (!inherits(residualizer, "torchqtl_residualizer") ||
        residualizer$n_samples != ncol(G) || residualizer$dtype != dtype ||
        !identical(residualizer$device, device)) {
      stop("prepared residualizer must match sample count, dtype and device", call. = FALSE)
    }
  }
  result <- torch::with_no_grad({
    g <- torch::torch_tensor(G, dtype = residualizer$tensor_dtype, device = device)
    y <- torch::torch_tensor(Y, dtype = residualizer$tensor_dtype, device = device)
    # Upstream calculates raw row variances when no projection is supplied.
    # Its subsequent normalization centers in both branches.
    gr <- g
    yr <- y
    if (residualizer$n_covariates > 0L) {
      gr <- torchqtl_residualize(g, residualizer)
      yr <- torchqtl_residualize(y, residualizer)
    }
    # torch var defaults to the sample variance (S-1), as in tensorQTL.
    genotype_var <- gr$var(dim = 2L, unbiased = TRUE)
    phenotype_var <- yr$var(dim = 2L, unbiased = TRUE)
    gc <- gr - gr$mean(dim = 2L, keepdim = TRUE)
    yc <- yr - yr$mean(dim = 2L, keepdim = TRUE)
    gn <- gc / gc$pow(2)$sum(dim = 2L, keepdim = TRUE)$sqrt()
    yn <- yc / yc$pow(2)$sum(dim = 2L, keepdim = TRUE)$sqrt()
    correlation <- gn$matmul(yn$t())
    list(cor = as.array(correlation$cpu()),
         genotype_var = as.numeric(as.array(genotype_var$cpu())),
         phenotype_var = as.numeric(as.array(phenotype_var$cpu())))
  })
  # Retain singleton axes and names when constructing host-side statistics.
  dimensions <- c(nrow(G), nrow(Y))
  dimension_names <- list(rownames(G), rownames(Y))
  correlation <- matrix(result$cor, nrow = dimensions[1L], ncol = dimensions[2L],
                        dimnames = dimension_names)
  valid_genotype <- apply(G, 1L, function(x) any(x != x[1L])) &
    is.finite(result$genotype_var) & result$genotype_var > 0
  valid_phenotype <- apply(Y, 1L, function(x) any(x != x[1L])) &
    is.finite(result$phenotype_var) & result$phenotype_var > 0
  valid <- outer(valid_genotype, valid_phenotype, "&") & is.finite(correlation)
  # Dot products may exceed unity by float roundoff. Handle exact perfect fits
  # with infinite signed t and zero SE; constant rows have unavailable results.
  correlation[] <- pmax(-1, pmin(1, correlation))
  correlation[!valid] <- NA_real_
  ratio <- sqrt(outer(result$genotype_var, result$phenotype_var, function(g, y) y / g))
  beta <- correlation * ratio
  se <- ratio * sqrt(pmax(0, 1 - correlation^2) / residualizer$df)
  t_stat <- beta / se
  # This form of SE remains defined when the correlation and beta are zero.
  pvalue <- 2 * stats::pt(abs(t_stat), df = residualizer$df, lower.tail = FALSE)
  statistics <- list(cor = correlation, beta = beta, se = se, t_stat = t_stat, pvalue = pvalue)
  for (name in names(statistics)) {
    dim(statistics[[name]]) <- dimensions
    dimnames(statistics[[name]]) <- dimension_names
    statistics[[name]][!valid] <- NA_real_
  }
  c(statistics, list(genotype_var = result$genotype_var,
                     phenotype_var = result$phenotype_var, df = residualizer$df,
                     valid_genotype = valid_genotype, valid_phenotype = valid_phenotype,
                     dtype = residualizer$dtype, device = device))
}
