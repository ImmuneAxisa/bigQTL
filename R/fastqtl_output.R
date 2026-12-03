fastqtl_output_open <- function(output_dir) {
  path <- file.path(output_dir, "fastqtl")
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create FastQTL output directory ", path, call. = FALSE)
  }
  if (length(list.files(path, all.files = TRUE, no.. = TRUE))) {
    stop("FastQTL output directory is not empty: ", path,
         ". Use a new output directory.", call. = FALSE)
  }
  normalizePath(path, mustWork = TRUE)
}

fastqtl_output_write_batch <- function(output, round, batch, nominal) {
  path <- file.path(output, sprintf("round-%04d-batch-%09d.parquet", round, batch))
  arrow::write_parquet(nominal, path)
  path
}
