test_that("only recoverable allocation failures replay a tile", {
  widths <- integer()
  out <- torchqtl_retry_tile(function(n) {
    widths <<- c(widths, n)
    if (n > 1L) stop("CUDA out of memory")
    NULL
  }, 7L)
  expect_identical(widths, c(7L, 3L, 1L))
  expect_identical(out, list(value = NULL, limit = 1L, retries = 2L))
  expect_error(torchqtl_retry_tile(function(n) stop("bad shape"), 8L), "bad shape")
  expect_error(torchqtl_retry_tile(function(n) stop("MPS backend out of memory"), 1L),
               "MPS backend out of memory")
})

test_that("replaying both variant and permutation tiles preserves every emitted row", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("libtorch required")
  set.seed(921)
  ids <- paste0("s", 1:24)
  G <- matrix(runif(24 * 7, 0, 2), 24, 7, dimnames = list(ids, paste0("v", 1:7)))
  Y <- matrix(G[, 2] + rnorm(24), dimnames = list(ids, "gene"))
  snps <- list(genotypes = bigstatsr::as_FBM(G), fam = data.frame(sample.ID = ids),
               map = data.frame(marker.ID = colnames(G), physical.pos = 1:7, chromosome = "1"))
  pheno <- bigPheno(Y)
  coords <- data.frame(pheno_name = "gene", chromosome = "1", start = 1, end = 7)
  input <- torchqtl_prepare_input(pheno, snps, coords, NULL, 0)
  orders <- torchqtl_orders(24, 11, 42)
  rows <- list()
  run <- function() torchqtl_perm_scan(input, 1L, orders = orders, block_variants = 6L,
    perm_batch = 8L, dtype = "float64", emit = function(x) rows[[length(rows) + 1L]] <<- x)
  expected <- run()
  expected_rows <- do.call(rbind, rows)
  rows <- list()
  original <- torchqtl_nominal
  local_mocked_bindings(torchqtl_nominal = function(G, ...) {
    fit <- original(G, ...)
    if (nrow(G) > 3L) stop("CUDA out of memory")
    fit
  })
  get_orders <- orders$get
  orders$get <- function(indices) {
    if (length(indices) > 4L) stop("cannot allocate vector")
    get_orders(indices)
  }
  replay <- run()
  expect_equal(replay$memory_retries, 2L)
  expect_identical(replay$lead, expected$lead)
  expect_identical(replay$n_tested, expected$n_tested)
  expect_equal(replay$maxima, expected$maxima, tolerance = 1e-12)
  actual_rows <- do.call(rbind, rows)
  expect_identical(actual_rows$snp, colnames(G))
  expect_equal(actual_rows, expected_rows, tolerance = 1e-12)

  # The same late OOM in the nominal path must never publish an extra
  # Parquet partition when the logical tile restarts at a smaller width.
  nominal <- marginalQTL(pheno, snps, coords, NULL, cis_window = 0, do_rint = FALSE,
    min_snps = 1L, output_dir = tempfile(), engine = "torch",
    torch_args = list(dtype = "float64", block_variants = 6L))
  stored <- as.data.frame(nominal$marginal)
  expect_identical(sort(stored$snp), colnames(G))
  expect_equal(stored$beta[match(colnames(G), stored$snp)], expected_rows$beta, tolerance = 1e-12)
  expect_equal(nominal$metadata$memory_retries, 1L)
})


test_that("accelerator scratch respects the tighter configured budget", {
  for (device in c("cuda:1", "mps")) {
    expect_equal(torchqtl_scratch_budget(4096, 2048, device)$effective_block_bytes, 2048)
    expect_equal(torchqtl_scratch_budget(1024, 2048, device)$effective_block_bytes, 1024)
  }
  expect_equal(torchqtl_scratch_budget(4096, 2048, "cpu")$effective_block_bytes, 4096)
  expect_equal(torchqtl_scratch_budget(NULL, NULL, "cuda:0")$effective_block_bytes, 64 * 1024^2)
  expect_error(torchqtl_scratch_budget(1024, -1, "cpu"), "device_block_bytes")
})
