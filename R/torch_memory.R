# Retry only a complete, uncommitted logical tile. Callers update reducers and
# output sinks after this function returns, so replay cannot duplicate rows.
torchqtl_retry_tile <- function(compute, limit) {
  if (!is.function(compute)) stop("compute must be a function", call. = FALSE)
  fastqtl_scalar(limit, "limit", 1, integer = TRUE)
  limit <- as.integer(limit)
  retries <- 0L
  repeat {
    attempt <- tryCatch(list(value = compute(limit)), error = function(error) list(error = error))
    if (is.null(attempt$error)) return(list(value = attempt$value, limit = limit, retries = retries))
    if (limit == 1L || !torchqtl_allocation_error(attempt$error)) stop(attempt$error)
    limit <- max(1L, limit %/% 2L)
    retries <- retries + 1L
    # Let R finalizers release temporary tensors before reusing allocator space.
    gc(verbose = FALSE)
  }
}

torchqtl_allocation_error <- function(error) {
  grepl(paste("out of memory", "not enough memory", "cannot allocate", "can't allocate",
              "failed to allocate", "allocation failed", "std::bad_alloc",
              "CUBLAS_STATUS_ALLOC_FAILED", sep = "|"),
        conditionMessage(error), ignore.case = TRUE)
}


# The combined scratch estimate bounds both host and device allocations. On
# CUDA the user can reserve more GPU headroom independently of host RAM. MPS
# uses the tighter limit on its shared memory pool. CPU has no separate pool.
torchqtl_scratch_budget <- function(block_bytes, device_block_bytes, device) {
  if (is.null(block_bytes)) block_bytes <- 64 * 1024^2
  fastqtl_scalar(block_bytes, "block_bytes", 1)
  if (!is.null(device_block_bytes))
    fastqtl_scalar(device_block_bytes, "device_block_bytes", 1)
  effective <- if (device == "cpu" || is.null(device_block_bytes)) block_bytes else
    min(block_bytes, device_block_bytes)
  list(block_bytes = block_bytes, device_block_bytes = device_block_bytes,
       effective_block_bytes = effective)
}
