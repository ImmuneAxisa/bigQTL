# Run the same release-oracle gate on every actual backend. A missing runtime
# is a skipped hardware run. An execution or numerical failure must fail it.
for (backend in c("cpu", "cuda", "mps")) {
  test_that(paste("public torch inference agrees with v1.0.10 on", backend), {
    skip_if_not_installed("torch")
    if (!torch::torch_is_installed()) skip("libtorch unavailable")
    if (backend == "cuda" && !torch::cuda_is_available()) skip("CUDA unavailable")
    if (backend == "mps" && (!"backends_mps_is_available" %in% getNamespaceExports("torch") ||
        !torch::backends_mps_is_available())) skip("Apple MPS unavailable")

    directory <- test_path("fixtures", "tensorqtl-v1.0.10")
    read <- function(name) read.delim(file.path(directory, paste0(name, ".tsv")), check.names = FALSE)
    mat <- function(name) {
      tab <- read(name)
      x <- as.matrix(tab[-1])
      rownames(x) <- tab[[1L]]
      x
    }
    resolved <- torchqtl_device(backend)
    inputs <- function(prefix = "") {
      G <- mat(paste0(prefix, "genotype"))
      Y <- mat(paste0(prefix, "phenotype"))
      snps <- list(genotypes = bigstatsr::as_FBM(t(G)), fam = data.frame(sample.ID = colnames(G)),
                   map = data.frame(marker.ID = rownames(G), chromosome = "1",
                                    physical.pos = seq(100, by = 10, length.out = nrow(G))))
      list(bigpheno = bigPheno(t(Y)), bigsnp = snps,
           pheno_coord = data.frame(pheno_name = rownames(Y), chromosome = "1", start = 130, end = 130),
           design_base = mat("covariates"), engine = "torch", do_rint = FALSE,
           min_snps = 1L, output_dir = NULL)
    }
    args <- inputs()
    opt <- list(device_block_bytes = 16 * 1024^2)
    if (backend != "cpu") opt$device <- backend
    nom <- do.call(marginalQTL, c(args, list(torch_args = opt)))
    expected <- read("nominal")
    expect_identical(nom$metadata$device, resolved)
    expect_equal(nom$metadata$effective_block_bytes, if (backend == "cpu") 64 * 1024^2 else 16 * 1024^2)
    expect_identical(nom$marginal$snp, expected$variant_id)
    expect_identical(nom$marginal$pheno, expected$phenotype_id)
    expect_identical(is.finite(nom$marginal$beta), is.finite(expected$beta))
    valid <- is.finite(expected$beta)
    for (field in c("beta", "se")) {
      ref <- expected[[field]][valid]
      expect_true(all(abs(nom$marginal[[field]][valid] - ref) <= 2e-6 + 2e-5 * abs(ref)))
    }
    expect_lt(max(abs(log10(nom$marginal$pvalue[valid]) - log10(expected$pvalue[valid]))), 2e-4)

    opt$fixed_permutations <- mat("fixed_permutations")
    opt$return_nominal <- FALSE
    perm <- do.call(run_conditional_qtl, c(args, list(torch_args = c(opt, list(mode = "permutation", lambda = 0)))))
    expected <- read("permutation_summary")
    expect_identical(perm$metadata$device, resolved)
    expect_identical(perm$lead$snp, expected$variant_id)
    expect_equal(perm$lead$r, expected$cor, tolerance = 2e-6)
    expect_equal(perm$lead$p_empirical, expected$p_empirical)
    expect_equal(perm$lead$exceedances, expected$exceedances)
    expect_true(all(perm$lead$eligible))

    expected <- read("independent")
    seed <- read("independent_input")
    opt$gene_thresholds <- data.frame(pheno_name = seed$phenotype_id, threshold = max(seed$pval_beta) * 1.01)
    fit <- do.call(run_conditional_qtl, c(inputs("independent_"), list(torch_args = opt)))
    expect_identical(fit$metadata$device, resolved)
    expect_identical(fit$independent$pheno, expected$phenotype_id)
    expect_identical(fit$independent$snp, expected$variant_id)
    expect_equal(fit$independent$rank, expected$rank)
    expect_true(any(fit$independent$snp != fit$independent$forward_snp))
  })
}
