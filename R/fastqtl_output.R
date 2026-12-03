# A completed batch consists of its lead summary and its optional nominal rows.
# Both are published by one rename on the output filesystem. The OS releases
# the writer lock if an R process is killed, so a later run can resume.
fastqtl_output_open <- function(output_dir, metadata, input_identity) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  path <- normalizePath(output_dir, mustWork = TRUE)
  lock <- filelock::lock(file.path(path, ".fastqtl.lock"), timeout = 0)
  if (is.null(lock)) stop("Another FastQTL scan is writing to ", path)
  ready <- FALSE
  on.exit(if (!ready) filelock::unlock(lock))

  manifest <- list(format = 1L, metadata = metadata, inputs = input_identity)
  run <- file.path(path, "fastqtl")
  manifest_file <- file.path(run, "manifest.rds")
  if (dir.exists(run)) {
    if (!file.exists(manifest_file) || !identical(readRDS(manifest_file), manifest)) {
      stop("FastQTL output belongs to different inputs or settings. Use a new output directory.")
    }
  } else {
    stage <- tempfile(".fastqtl-init-", tmpdir = path)
    if (!dir.create(stage)) stop("Cannot initialize FastQTL output in ", path)
    on.exit(unlink(stage, recursive = TRUE), add = TRUE)
    saveRDS(manifest, file.path(stage, "manifest.rds"))
    if (!file.rename(stage, run)) stop("Cannot publish FastQTL run manifest")
  }
  ready <- TRUE
  list(path = run, lock = lock, metadata = metadata)
}

fastqtl_output_close <- function(output) {
  filelock::unlock(output$lock)
}

fastqtl_batch_dir <- function(output, round, batch) {
  file.path(output$path, sprintf("round-%04d-batch-%09d", round, batch))
}

fastqtl_output_read_batch <- function(output, round, batch) {
  path <- fastqtl_batch_dir(output, round, batch)
  if (dir.exists(path)) readRDS(file.path(path, "lead.rds"))
}

fastqtl_output_cache_batch <- function(output, round, batch, lead_batch, nominal_batch) {
  path <- fastqtl_batch_dir(output, round, batch)
  stage <- tempfile(".batch-", tmpdir = output$path)
  if (!dir.create(stage)) stop("Cannot stage FastQTL results in ", output$path)
  on.exit(unlink(stage, recursive = TRUE))
  saveRDS(lead_batch, file.path(stage, "lead.rds"))
  if (!is.null(nominal_batch) && nrow(nominal_batch)) {
    arrow::write_parquet(nominal_batch, file.path(stage, "nominal.parquet"))
  }
  if (!file.rename(stage, path)) stop("Cannot publish FastQTL batch ", batch)
  invisible(NULL)
}

fastqtl_output_finish <- function(output, lead, nominal_template) {
  path <- file.path(output$path, "lead.parquet")
  if (!file.exists(path)) {
    stage <- tempfile(".lead-", tmpdir = output$path)
    on.exit(unlink(stage))
    arrow::write_parquet(lead, stage)
    if (!file.rename(stage, path)) stop("Cannot publish FastQTL lead results")
  }
  batches <- list.files(output$path, "^round-[0-9]+-batch-[0-9]+$", full.names = TRUE)
  files <- file.path(batches, "nominal.parquet")
  files <- files[file.exists(files)]
  nominal <- if (length(files)) arrow::open_dataset(files, format = "parquet") else nominal_template
  list(nominal = nominal, lead = lead, metadata = output$metadata)
}
