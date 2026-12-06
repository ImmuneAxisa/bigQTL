fastqtl_output_open <- function(output_dir, engine = "fastqtl") {
  path <- file.path(output_dir, engine)
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create FastQTL output directory ", path, call. = FALSE)
  }
  if (length(list.files(path, all.files = TRUE, no.. = TRUE))) {
    stop("FastQTL output directory is not empty: ", path,
         ". Use a new output directory.", call. = FALSE)
  }
  output <- new.env(parent = emptyenv())
  output$path <- normalizePath(path, mustWork = TRUE)
  output$files <- character()
  output$next_file <- 0L
  output$pending_rows <- 0
  output
}

fastqtl_output_write_batch <- function(output, chromosome, step, batch, analysis = "nominal") {
  output$next_file <- output$next_file + 1L
  directory <- file.path(
    output$path, analysis,
    paste0("chromosome=", utils::URLencode(chromosome, reserved = TRUE, repeated = TRUE)),
    paste0("step=", step)
  )
  if (!dir.exists(directory) && !dir.create(directory, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create FastQTL partition directory ", directory, call. = FALSE)
  }
  path <- file.path(directory, sprintf("part-%09d.parquet", output$next_file))
  temporary <- paste0(path, ".partial")
  on.exit(unlink(temporary), add = TRUE)
  arrow::write_parquet(batch, temporary)
  if (!file.rename(temporary, path)) stop("Cannot finalize FastQTL output file ", path, call. = FALSE)
  output$files <- c(output$files, path)
  invisible(path)
}
