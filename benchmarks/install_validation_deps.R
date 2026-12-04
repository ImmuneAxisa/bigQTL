# Called by reproduce_validation.sh. Uses a writable, isolated R library.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
dir.create(args[[1L]], recursive = TRUE, showWarnings = FALSE)
.libPaths(c(normalizePath(args[[1L]]), .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 1200)
# Let Arrow use a compatible prebuilt libarrow when available.
Sys.setenv(NOT_CRAN = "true", LIBARROW_BINARY = "true")
needed <- c("bigstatsr", "bigsnpr", "arrow", "Rcpp", "RcppArmadillo", "rmio",
            "jsonlite", "digest", "data.table", "knitr", "rmarkdown", "dplyr",
            "nlshrink", "filelock")
missing <- needed[!vapply(needed, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing)) install.packages(missing, Ncpus = 1L)
stopifnot(all(vapply(needed, requireNamespace, logical(1L), quietly = TRUE)))
# Native R PGEN decoding replaces the Python numpy/pgenlib preparation path.
# Pin source and verify it before installing; no GitHub installer is required.
pgen_version <- "0.7.1"
if (!requireNamespace("pgenlibr", quietly = TRUE) ||
    as.character(utils::packageVersion("pgenlibr")) != pgen_version) {
  if ("pgenlibr" %in% loadedNamespaces()) unloadNamespace("pgenlibr")
  archive <- tempfile(fileext = ".tar.gz")
  filename <- paste0("pgenlibr_", pgen_version, ".tar.gz")
  checksum <- "64c350efc0de82ac4e16e4f94798a3f834cd967713ceb6d029396eca0dbc4365"
  urls <- c(paste0("https://cran.r-project.org/src/contrib/", filename),
            paste0("https://cran.r-project.org/src/contrib/Archive/pgenlibr/", filename))
  downloaded <- FALSE
  for (url in urls) {
    status <- tryCatch(utils::download.file(url, archive, mode = "wb", quiet = TRUE),
                       error = function(e) 1L)
    if (identical(status, 0L)) { downloaded <- TRUE; break }
  }
  if (!downloaded || digest::digest(file = archive, algo = "sha256", serialize = FALSE) != checksum) {
    stop("Cannot obtain the pinned pgenlibr source with the expected SHA256")
  }
  utils::install.packages(archive, repos = NULL, type = "source", lib = .libPaths()[1L])
  unlink(archive)
}
stopifnot(requireNamespace("pgenlibr", quietly = TRUE),
          as.character(utils::packageVersion("pgenlibr")) == pgen_version)
stopifnot(arrow::arrow_with_parquet())
print(sessionInfo())
