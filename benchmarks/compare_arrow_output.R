#!/usr/bin/env Rscript
# Compare saved statistics by phenotype, SNP and conditioning step.
# Normalize the archived round column only when reading historical output.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(4L, 5L) || (length(args) == 5L && args[5L] != "permutation")) {
  stop("Usage: Rscript benchmarks/compare_arrow_output.R <new> <old> <legacy or -> <report> [permutation]")
}

key <- c("pheno", "snp", "step")
statistics <- c("beta", "se", "t_stat", "pvalue")
if (length(args) == 5L) statistics <- c(statistics, "cor", "p_perm", "p_beta", "p_emp2")
read_stats <- function(path, layout) {
  root <- switch(layout, new = file.path(path, "fastqtl", "nominal"),
                 old = file.path(path, "fastqtl"), legacy = file.path(path, "stepwise"))
  pattern <- if (layout == "old") "^round-.*-batch-.*\\.parquet$" else "\\.parquet$"
  files <- list.files(root, pattern, recursive = TRUE, full.names = TRUE)
  stopifnot(length(files) > 0L)
  dataset <- if (layout == "new") {
    stage <- if (any(startsWith(basename(dirname(files)), "step="))) "step" else "round"
    partitioning <- do.call(arrow::hive_partition,
                            setNames(list(arrow::utf8(), arrow::int32()), c("chromosome", stage)))
    arrow::open_dataset(root, partitioning = partitioning)
  } else arrow::open_dataset(if (layout == "old") files else root)
  if (layout == "new") {
    stopifnot("chromosome" %in% names(dataset), any(c("step", "round") %in% names(dataset)),
              !"fdr" %in% names(dataset))
  }
  columns <- c("pheno", "snp", statistics, intersect(c("step", "round"), names(dataset)),
               if (layout == "new") "chromosome")
  values <- data.table::as.data.table(as.data.frame(arrow::Scanner$create(dataset, columns = columns)$ToTable()))
  if (!"step" %in% names(values) && "round" %in% names(values)) {
    data.table::setnames(values, "round", "step")
  }
  if (!"step" %in% names(values)) values[, step := 0L]
  if ("round" %in% names(values)) values[, round := NULL]
  values[, step := as.integer(step)]
  stopifnot(!anyNA(values[, ..key]), !anyDuplicated(values, by = key))
  data.table::setorderv(values, key)
  chromosomes <- NULL
  shard_rows <- if (layout == "new") {
    chromosomes <- sort(unique(values$chromosome))
    expected <- sort(unique(utils::URLdecode(sub("^chromosome=", "", basename(dirname(dirname(files)))))))
    chromosome_count <- values[, data.table::uniqueN(chromosome), by = pheno]$V1
    stopifnot(!anyNA(values$chromosome), identical(chromosomes, expected), all(chromosome_count == 1L))
    vapply(files, function(file) arrow::ParquetFileReader$create(file)$num_rows, numeric(1L))
  }
  list(values = values, files = length(files), columns = names(dataset), chromosomes = chromosomes,
       shard_rows = shard_rows)
}

compare <- function(reference, other, exact = FALSE) {
  x <- reference$values
  y <- other$values
  same_key <- nrow(x) == nrow(y) && all(vapply(key, function(column) {
    identical(x[[column]], y[[column]])
  }, logical(1L)))
  result <- list(pairs = nrow(y), files = other$files, columns = other$columns,
                 identical_keys = same_key, pass = FALSE)
  if (!same_key) return(result)
  errors <- lapply(statistics, function(column) {
    a <- x[[column]]
    b <- y[[column]]
    valid <- identical(is.finite(a), is.finite(b)) && identical(a[!is.finite(a)], b[!is.finite(b)])
    selected <- is.finite(a) & is.finite(b)
    delta <- abs(a[selected] - b[selected])
    max_error <- if (length(delta)) max(delta) else NA_real_
    pass <- if (exact) identical(a, b) else {
      valid && all(delta <= 1e-6 + 1e-5 * abs(b[selected]))
    }
    list(max_abs = max_error, pass = pass)
  })
  result$statistics <- setNames(errors, statistics)
  positive <- is.finite(x$pvalue) & is.finite(y$pvalue) & x$pvalue > 0 & y$pvalue > 0
  log_delta <- abs(log10(x$pvalue[positive]) - log10(y$pvalue[positive]))
  result$max_abs_log10_p <- if (length(log_delta)) max(log_delta) else NA_real_
  result$pass <- all(vapply(errors, `[[`, logical(1L), "pass")) && all(log_delta <= 1e-3) &&
    identical(x$pvalue == 0, y$pvalue == 0)
  result
}

new <- read_stats(args[1L], "new")
old <- read_stats(args[2L], "old")
baseline <- compare(new, old, exact = TRUE)
rm(old)
gc()
legacy <- if (args[3L] != "-") compare(new, read_stats(args[3L], "legacy"))
read_lead <- function(path) {
  result <- data.table::as.data.table(arrow::read_parquet(file.path(path, "fastqtl", "lead.parquet")))
  if (!"step" %in% names(result)) data.table::setnames(result, "round", "step")
  if ("round" %in% names(result)) result[, round := NULL]
  data.table::setorderv(result, c("pheno", "step"))
}
new_lead <- read_lead(args[1L])
old_lead <- read_lead(args[2L])
# Archived native builds also emitted the redundant FastQTL empirical alias.
ignored_legacy_fields <- intersect("p_empirical", names(old_lead))
changed_lead_columns <- setdiff(union(names(new_lead), names(old_lead)), ignored_legacy_fields)
changed_lead_columns <- changed_lead_columns[!vapply(changed_lead_columns, function(column) {
  identical(new_lead[[column]], old_lead[[column]])
}, logical(1L))]
lead <- list(rows = nrow(new_lead), identical = !length(changed_lead_columns),
             changed_columns = as.list(changed_lead_columns),
             ignored_legacy_fields = as.list(ignored_legacy_fields))
report <- list(new = list(pairs = nrow(new$values), files = new$files, columns = new$columns,
                         chromosomes = as.list(new$chromosomes)),
               new_shard_rows = unname(new$shard_rows),
               old_native = baseline, legacy = legacy, native_lead = lead)
jsonlite::write_json(report, args[4L], auto_unbox = TRUE, pretty = TRUE)
if (!baseline$pass || (!is.null(legacy) && !legacy$pass) || !lead$identical) {
  stop("Arrow output parity gate failed. See ", args[4L])
}
