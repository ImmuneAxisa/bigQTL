# Called by reproduce_validation.py. Uses a writable, isolated R library.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
dir.create(args[[1L]], recursive = TRUE, showWarnings = FALSE)
.libPaths(c(normalizePath(args[[1L]]), .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 1200)
# Let Arrow use a compatible prebuilt libarrow when available.
Sys.setenv(NOT_CRAN = "true", LIBARROW_BINARY = "true")
needed <- c("bigstatsr", "bigsnpr", "arrow", "Rcpp", "RcppArmadillo", "rmio",
            "jsonlite", "digest", "data.table", "knitr", "rmarkdown", "dplyr",
            "nlshrink", "reticulate", "filelock")
missing <- needed[!vapply(needed, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing)) install.packages(missing, Ncpus = 1L)
stopifnot(all(vapply(needed, requireNamespace, logical(1L), quietly = TRUE)))
stopifnot(arrow::arrow_with_parquet())
print(sessionInfo())
