# Permutation correlation operations follow tensorQTL v1.0.10 cis.py.
# Copyright and BSD-3-Clause terms are in inst/licenses/tensorqtl-BSD-3-Clause.txt.

# A bounded, replayable source of sample permutations. Fixed orders have the
# same S-by-B one-based convention as fastqtl_cis. Generated orders are keyed
# by their global permutation index so batching does not change the null.
torchqtl_orders <- function(n, n_perm, seed = 1L, fixed_permutations = NULL) {
  fastqtl_scalar(n, "n", 3, integer = TRUE)
  if (!is.null(fixed_permutations) && missing(n_perm)) n_perm <- ncol(fixed_permutations)
  fastqtl_scalar(n_perm, "n_perm", 1, integer = TRUE)
  fastqtl_scalar(seed, "seed", 0, integer = TRUE)
  if (!is.null(fixed_permutations)) {
    if (!is.matrix(fixed_permutations) || !is.numeric(fixed_permutations) ||
        !identical(dim(fixed_permutations), c(as.integer(n), as.integer(n_perm))) ||
        any(!is.finite(fixed_permutations)) ||
        !all(vapply(seq_len(n_perm), function(j) {
          identical(as.numeric(sort(fixed_permutations[, j])), as.numeric(seq_len(n)))
        }, logical(1L)))) {
      stop("fixed_permutations must contain one permutation of aligned sample indices per column")
    }
    storage.mode(fixed_permutations) <- "integer"
  }
  get_orders <- function(indices) {
    if (!is.numeric(indices) || any(!is.finite(indices)) ||
        any(indices != as.integer(indices)) || any(indices < 1L | indices > n_perm)) {
      stop("permutation indices must be integers between 1 and n_perm")
    }
    if (!is.null(fixed_permutations)) return(fixed_permutations[, indices, drop = FALSE])
    existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    previous <- if (existed) get(".Random.seed", envir = .GlobalEnv) else NULL
    previous_kind <- RNGkind()
    on.exit({
      do.call(RNGkind, as.list(previous_kind))
      if (existed) assign(".Random.seed", previous, envir = .GlobalEnv) else
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    })
    result <- matrix(0L, nrow = n, ncol = length(indices))
    for (j in seq_along(indices)) {
      # Integer arithmetic is performed in double to avoid integer overflow.
      local_seed <- as.integer((as.double(seed) + (as.double(indices[j]) - 1) * 104729) %% 2147483647)
      set.seed(local_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
      result[, j] <- sample.int(n)
    }
    result
  }
  structure(list(n = as.integer(n), n_perm = as.integer(n_perm), seed = seed,
                 fixed = !is.null(fixed_permutations), get = get_orders), class = "torchqtl_orders")
}

torchqtl_normalize_rows <- function(M, projection) {
  residual <- M
  if (projection$n_covariates > 0L) residual <- torchqtl_residualize(M, projection)
  centered <- residual - residual$mean(dim = 2L, keepdim = TRUE)
  norm_sq <- centered$pow(2)$sum(dim = 2L, keepdim = TRUE)
  raw_norm_sq <- if (projection$n_covariates) {
    M$var(dim = 2L, keepdim = TRUE) * (projection$n_samples - 1L)
  } else norm_sq
  valid <- torchqtl_residual_valid(raw_norm_sq, norm_sq, projection$dtype)
  torchqtl_normalize_residual(centered, norm_sq, valid)
}

# First-pass maxima are provisional until every null column has been checked
# for each variant. A row with any invalid null correlation is excluded from
# all permutations, matching the release's whole-row NaN filter.
torchqtl_null_tiles <- function(G, y, projection, orders, perm_batch) {
  normalized <- torchqtl_normalize_rows(
    torch::torch_tensor(G, dtype = projection$tensor_dtype, device = projection$device), projection)
  maxima <- rep(-Inf, orders$n_perm)
  eligible <- rep(TRUE, nrow(G))
  start <- 1L
  retries <- 0L
  while (start <= orders$n_perm) {
    attempt <- torchqtl_retry_tile(function(limit) {
      indices <- seq.int(start, min(start + limit - 1L, orders$n_perm))
      shuffled <- t(matrix(y[orders$get(indices)], nrow = length(y), ncol = length(indices)))
      # Shuffle original values before residualizing against the current model.
      permuted <- torchqtl_normalize_rows(
        torch::torch_tensor(shuffled, dtype = projection$tensor_dtype, device = projection$device), projection)
      correlations <- as.array(normalized$matmul(permuted$t())$pow(2)$cpu())
      dim(correlations) <- c(nrow(G), length(indices))
      list(indices = indices, correlations = correlations)
    }, perm_batch)
    perm_batch <- attempt$limit
    retries <- retries + attempt$retries
    indices <- attempt$value$indices
    correlations <- attempt$value$correlations
    invalid <- !is.finite(correlations)
    eligible <- eligible & rowSums(invalid) == 0L
    correlations[invalid] <- -Inf
    maxima[indices] <- apply(correlations, 2L, max)
    start <- utils::tail(indices, 1L) + 1L
  }
  list(maxima = maxima, eligible = eligible, memory_retries = retries, perm_batch = perm_batch)
}

torchqtl_perm_scan <- function(input, i, C = input$C, orders,
                               block_variants = 128L, block_bytes = 64 * 1024^2,
                               perm_batch = 128L, dtype = "float32", do_rint = FALSE,
                               emit = NULL, excluded = integer(), device = "cpu",
                               compute_null = TRUE) {
  if (!inherits(input, "torchqtl_input")) stop("input must be a torchqtl_input")
  if (!inherits(orders, "torchqtl_orders") || orders$n != length(input$sample_ids)) {
    stop("orders must match the aligned sample count")
  }
  fastqtl_scalar(i, "i", 1, maximum = length(input$phenotype_ids), integer = TRUE)
  fastqtl_scalar(block_variants, "block_variants", 1, integer = TRUE)
  fastqtl_scalar(block_bytes, "block_bytes", 1)
  fastqtl_scalar(perm_batch, "perm_batch", 1, integer = TRUE)
  if (!is.logical(do_rint) || length(do_rint) != 1L || is.na(do_rint)) stop("do_rint must be TRUE or FALSE")
  if (!is.null(emit) && !is.function(emit)) stop("emit must be a function or NULL")
  if (!is.numeric(excluded) || any(!is.finite(excluded)) || any(excluded != as.integer(excluded)) ||
      any(excluded < 1L | excluded > length(input$variant_ids))) stop("excluded must contain genotype column indices")
  device <- torchqtl_device(device, dtype)
  projection <- torchqtl_residualizer(C, length(input$sample_ids), dtype, device)
  n <- length(input$sample_ids)
  # Scratch accounting includes decoded host matrices, tensor copies,
  # normalized rows, shuffled values, and V-by-B products. Q, C and the B-vector
  # of maxima remain resident outside this tile budget.
  if (compute_null && block_bytes < 192 * n + 16) stop("block_bytes cannot hold one variant and one permutation")
  variant_limit <- min(block_variants, max(1, floor(block_bytes / (256 * n))))
  batch_limit <- min(perm_batch, floor((block_bytes - 128 * n * variant_limit) /
                                      (64 * n + 16 * variant_limit)))
  batch_limit <- max(1L, as.integer(batch_limit))
  candidates <- torchqtl_window_indices(input, i)
  result <- list(lead = NA_integer_, r = NA_real_, beta = NA_real_, se = NA_real_, pvalue = NA_real_,
                 df = projection$df, n_tested = 0L, maxima = rep(NA_real_, orders$n_perm),
                 status = "no_cis", n_candidates = length(candidates), memory_retries = 0L,
                 qr_device = projection$qr_device, device = device,
                 block_variants = variant_limit, perm_batch = batch_limit)
  if (!length(candidates)) return(result)
  maxima <- rep(-Inf, orders$n_perm)
  offset <- 1L
  best <- -Inf
  null_tested <- 0L
  y <- NULL
  torch::with_no_grad({
    while (offset <= length(candidates)) {
      attempt <- torchqtl_retry_tile(function(limit) {
        tile <- torchqtl_read_tile(input, i, offset, limit, block_bytes, candidates = candidates)
        if (!nrow(tile$G)) return(list(tile = tile))
        tile_y <- if (is.null(y)) tile$Y else y
        if (is.null(y) && do_rint) tile_y[] <- rint(as.numeric(tile_y))
        G <- torchqtl_impute_tile(tile, dtype, device)
        fit <- torchqtl_nominal(G, tile_y, dtype = dtype, device = device, residualizer = projection)
        omitted <- tile$variant_indices %in% excluded
        usable <- which(fit$fit_status[, 1L] == torchqtl_fit_status[["ok"]] & !omitted)
        null <- NULL
        null_count <- 0L
        null_retries <- 0L
        null_batch <- batch_limit
        if (compute_null && length(usable)) {
          null_G <- G[usable, , drop = FALSE]
          null <- torchqtl_null_tiles(null_G, as.numeric(tile_y), projection, orders, batch_limit)
          null_retries <- null$memory_retries
          null_batch <- null$perm_batch
          if (!all(null$eligible)) {
            null_G <- null_G[null$eligible, , drop = FALSE]
            if (nrow(null_G)) {
              replay <- torchqtl_null_tiles(null_G, as.numeric(tile_y), projection, orders, null$perm_batch)
              if (!all(replay$eligible)) stop("null eligibility changed during replay")
              null_retries <- null_retries + replay$memory_retries
              null_batch <- replay$perm_batch
              null <- replay
            } else null <- NULL
          }
          null_count <- nrow(null_G)
        }
        list(tile = tile, G = G, y = tile_y, fit = fit, omitted = omitted,
             null = null, null_count = null_count, null_retries = null_retries, null_batch = null_batch)
      }, variant_limit)
      variant_limit <- attempt$limit
      result$memory_retries <- result$memory_retries + attempt$retries
      tile <- attempt$value$tile
      offset <- tile$next_offset
      if (!nrow(tile$G)) next
      y <- attempt$value$y
      G <- attempt$value$G
      fit <- attempt$value$fit
      omitted <- attempt$value$omitted
      score <- as.numeric(fit$cor)^2
      score[omitted] <- NA_real_
      result$n_tested <- result$n_tested + sum(is.finite(score))
      winner <- which.max(score)
      if (length(winner) && score[winner] > best) {
        best <- score[winner]
        result$lead <- as.integer(tile$variant_indices[winner])
        result$r <- as.numeric(fit$cor[winner, 1L])
        result$beta <- as.numeric(fit$beta[winner, 1L])
        result$se <- as.numeric(fit$se[winner, 1L])
        result$pvalue <- as.numeric(fit$pvalue[winner, 1L])
      }
      if (!is.null(emit)) {
        observed <- data.frame(snp = rownames(G), beta = as.numeric(fit$beta), se = as.numeric(fit$se),
                                t_stat = as.numeric(fit$t_stat), pvalue = as.numeric(fit$pvalue),
                                fit_status = as.integer(fit$fit_status))
        observed[omitted, c("beta", "se", "t_stat", "pvalue")] <- NA_real_
        observed$fit_status[omitted] <- torchqtl_fit_status[["conditioned"]]
        emit(observed)
      }
      null <- attempt$value$null
      result$memory_retries <- result$memory_retries + attempt$value$null_retries
      batch_limit <- attempt$value$null_batch
      if (!is.null(null)) {
        null_tested <- null_tested + attempt$value$null_count
        maxima <- pmax(maxima, null$maxima)
      }
    }
  })
  result$status <- if (!result$n_tested) "no_valid_variants" else if (compute_null && (!null_tested ||
    any(!is.finite(maxima)))) "no_valid_null" else "ok"
  result$block_variants <- variant_limit
  result$perm_batch <- batch_limit
  if (compute_null && result$status == "ok") result$maxima <- pmin(maxima, 1)
  result
}
