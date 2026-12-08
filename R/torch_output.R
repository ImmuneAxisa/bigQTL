# Stage each run on the destination filesystem. A failed scan leaves its
# destination available for retry, and concurrent runs publish at most once.
torchqtl_output_open <- function(output_dir) {
  if (is.null(output_dir)) return(NULL)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  parent <- normalizePath(output_dir, mustWork = TRUE)
  root <- file.path(parent, "torch")
  if (file.exists(root) &&
      (!dir.exists(root) || length(list.files(root, all.files = TRUE, no.. = TRUE)))) {
    stop("Torch output directory is not empty: ", root)
  }
  staging <- tempfile(".torch-", tmpdir = parent)
  output <- fastqtl_output_open(staging, "torch")
  output$staging <- staging
  output$root <- root
  output
}

torchqtl_output_finish <- function(output, parts, templates) {
  tables <- names(templates)
  paths <- vector("list", length(tables))
  if (length(tables)) names(paths) <- paste0(tables, "_dir")
  if (is.null(output)) {
    for (name in tables) {
      if (length(parts[[name]])) templates[[name]] <- do.call(rbind, parts[[name]])
    }
  } else {
    for (name in tables) {
      directory <- file.path(output$path, name)
      if (!dir.exists(directory)) {
        if (!dir.create(directory)) stop("Cannot create torch output table ", directory)
        arrow::write_parquet(templates[[name]], file.path(directory, "part-empty.parquet"))
      }
    }
    if (!file.rename(output$path, output$root)) {
      stop("Cannot publish torch results to ", output$root)
    }
    for (name in tables) {
      path <- file.path(output$root, name)
      templates[[name]] <- arrow::open_dataset(path, partitioning =
        arrow::hive_partition(chromosome = arrow::utf8(), step = arrow::int32()))
      paths[[paste0(name, "_dir")]] <- path
    }
  }
  c(templates, paths)
}


torchqtl_marginal_template <- function() {
  result <- fastqtl_nominal_template(FALSE, TRUE)
  result$fit_status <- integer()
  result
}
