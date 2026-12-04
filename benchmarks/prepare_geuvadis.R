#!/usr/bin/env Rscript

## ---- geuvadis-assets
tensorqtl_commit <- "0c4db65a0cdc47f3b824ae530b89d270ef5e0096"
geuvadis_prefix <- "GEUVADIS.445_samples."
geuvadis_geno <- paste0(geuvadis_prefix, "GRCh38.20170504.maf01.filtered.nodup.chr18")
geuvadis_assets <- data.frame(
  name = c(paste0(geuvadis_geno, c(".pgen", ".pvar", ".psam")),
           paste0(geuvadis_prefix, c("expression.bed.gz", "covariates.txt"))),
  size = c(24290193, 28327814, 4459, 27631128, 195635),
  sha256 = c("71b72570eb7326ae97084a7b2576cf759e269800001636c5dc51318943465173",
             "98ce39cf8cb71f7d2080d1577315780aaf0d2d4748c9e6a8ccfd9cb642d89ba8",
             "e8e757f42399bd7ee7065f365a4b3e7c5134170b71219ad5280331efb3bc14a4",
             "2e05f173907e4ba1e9fa4d5c5ad5389d2852f5aaf0eda72dc5c9d6865a80f562",
             "9272de9fff68985b34f78fbdb5c4e393ae776949f70d2463b04d8c4bd94a27cf"),
  stringsAsFactors = FALSE
)

fetch_geuvadis_assets <- function(cache) {
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  base_url <- paste0("https://raw.githubusercontent.com/broadinstitute/tensorqtl/",
                     tensorqtl_commit, "/example/data/")
  old_options <- options(timeout = max(120, getOption("timeout")))
  on.exit(options(old_options))
  for (i in seq_len(nrow(geuvadis_assets))) {
    asset <- geuvadis_assets[i, ]
    path <- file.path(cache, asset$name)
    download <- !file.exists(path)
    candidate <- if (download) tempfile(paste0(asset$name, ".part-"), cache) else path
    tryCatch({
      if (download) {
        status <- download.file(paste0(base_url, asset$name), candidate,
                                mode = "wb", method = "libcurl", quiet = TRUE)
        if (status != 0L) stop("Could not download ", asset$name)
      }
      if (!isTRUE(file.size(candidate) == asset$size) ||
          digest::digest(file = candidate, algo = "sha256") != asset$sha256) {
        stop("Size or SHA256 mismatch: ", path)
      }
      if (download && !file.rename(candidate, path)) stop("Could not cache ", path)
    }, finally = if (download) unlink(candidate))
  }
}

## ---- geuvadis-phenotypes
align_geuvadis_samples <- function(source, target) {
  if (anyDuplicated(source) || !setequal(source, target)) {
    stop("Expected the same unique 445 GEUVADIS samples in each asset")
  }
  match(target, source)
}

read_geuvadis_bed <- function(path, genes, samples) {
  stream <- gzfile(path, "rt")
  on.exit(close(stream))
  header <- strsplit(readLines(stream, n = 1L), "\t", fixed = TRUE)[[1L]]
  sample_index <- align_geuvadis_samples(header[-(1:4)], samples)
  lines <- character()
  while (length(lines) < genes) {
    chunk <- readLines(stream, n = 1024L)
    if (!length(chunk)) stop("Too few chr18 phenotypes in ", path)
    lines <- c(lines, chunk[startsWith(chunk, "chr18\t")])
  }
  bed <- do.call(rbind, strsplit(lines[seq_len(genes)], "\t", fixed = TRUE))
  tss <- as.integer(bed[, 3L])
  if (is.unsorted(tss) || any(tss - as.integer(bed[, 2L]) != 1L)) {
    stop("Expected sorted one-base chr18 TSS intervals")
  }
  bed[, c(1:4, 4L + sample_index), drop = FALSE]
}

read_geuvadis_covariates <- function(path, samples) {
  rows <- do.call(rbind, strsplit(readLines(path), "\t", fixed = TRUE))
  sample_index <- align_geuvadis_samples(rows[1L, -1L], samples)
  rows[-1L, c(1L, 1L + sample_index), drop = FALSE]
}

write_geuvadis_tsv <- function(rows, path) {
  write.table(rows, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

## ---- geuvadis-dosages
write_geuvadis_dosages <- function(pgen, pvar, selected, samples, out, reference) {
  reader <- pgenlibr::NewPgen(pgen, raw_sample_ct = length(samples))
  on.exit(pgenlibr::ClosePgen(reader))
  stopifnot(pgenlibr::GetVariantCt(reader) == nrow(pvar))
  binary <- file(file.path(out, "dosages.f32"), "wb")
  on.exit(close(binary), add = TRUE)
  if (reference) {
    vcf <- file(file.path(out, "reference.vcf"), "wt")
    on.exit(close(vcf), add = TRUE)
    writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=chr18>",
                 '##FORMAT=<ID=DS,Number=1,Type=Float,Description="ALT dosage">',
                 paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                         "FORMAT", samples), collapse = "\t")), vcf)
  }

  kept <- logical(length(selected))
  imputed <- 0L
  reference_seconds <- 0
  for (start in seq.int(1L, length(selected), by = 1024L)) {
    chunk <- seq.int(start, min(start + 1023L, length(selected)))
    # ReadList has samples in rows and variants in columns. Biallelic dosages count ALT.
    decoded <- pgenlibr::ReadList(reader, selected[chunk])
    for (j in seq_along(chunk)) {
      i <- chunk[[j]]
      values <- decoded[, j]
      missing <- is.na(values)
      present <- values[!missing]
      if (!length(present) || all(present == present[[1L]])) next
      if (any(!is.finite(present) | present < 0 | present > 2)) {
        stop("Invalid dosage: ", pvar[selected[[i]], 3L])
      }
      if (any(missing)) {
        imputed <- imputed + sum(missing)
        values[missing] <- mean(present)
      }
      packed <- writeBin(values, raw(), size = 4L, endian = "little")
      writeBin(packed, binary)
      kept[[i]] <- TRUE
      if (reference) {
        started <- proc.time()[["elapsed"]]
        values32 <- readBin(packed, "double", length(samples), size = 4L, endian = "little")
        fields <- c(pvar[selected[[i]], ], ".", "PASS", ".", "DS", sprintf("%.9g", values32))
        writeLines(paste(fields, collapse = "\t"), vcf)
        reference_seconds <- reference_seconds + proc.time()[["elapsed"]] - started
      }
    }
  }
  list(kept = selected[kept], imputed = imputed, reference_seconds = reference_seconds)
}

## ---- geuvadis-reference
index_geuvadis_reference <- function(out, bed, covars, samples) {
  bed_path <- file.path(out, "reference.bed")
  write_geuvadis_tsv(rbind(c("#chr", "start", "end", "gene_id", samples), bed), bed_path)
  write_geuvadis_tsv(rbind(c("id", samples), covars), file.path(out, "reference.covariates.txt"))
  for (preset in c("vcf", "bed")) {
    path <- file.path(out, paste0("reference.", preset))
    if (system2("bgzip", c("-f", shQuote(path))) != 0L ||
        system2("tabix", c("-f", "-p", preset, shQuote(paste0(path, ".gz")))) != 0L) {
      stop("Could not compress and index ", path)
    }
  }
}

## ---- geuvadis-prepare
prepare_geuvadis <- function(work_dir, genes = 8L, window = 1000000L, reference = FALSE) {
  if (!is.finite(genes) || genes != trunc(genes) || genes < 1L || genes > 301L ||
      !is.finite(window) || window != trunc(window) || window < 0L) {
    stop("--genes must be an integer from 1 to 301 and --window a nonnegative integer")
  }
  if (reference && any(!nzchar(Sys.which(c("bgzip", "tabix"))))) {
    stop("--reference requires bgzip and tabix on PATH")
  }

  started <- proc.time()[["elapsed"]]
  cache <- file.path(work_dir, "assets")
  fetch_geuvadis_assets(cache)
  asset_seconds <- proc.time()[["elapsed"]] - started
  work_dir <- normalizePath(work_dir, mustWork = TRUE)
  out <- file.path(work_dir, paste0("genes-", genes, "-window-",
                                    format(window, scientific = FALSE, trim = TRUE)))
  dir.create(out, showWarnings = FALSE)
  started <- proc.time()[["elapsed"]]

  pfile <- file.path(cache, geuvadis_geno)
  samples <- read.delim(paste0(pfile, ".psam"), check.names = FALSE,
                        colClasses = "character")[["#IID"]]
  stopifnot(length(samples) == 445L, !anyNA(samples), !anyDuplicated(samples))
  bed <- read_geuvadis_bed(file.path(cache, paste0(geuvadis_prefix, "expression.bed.gz")),
                           genes, samples)
  covars <- read_geuvadis_covariates(file.path(cache, paste0(geuvadis_prefix, "covariates.txt")),
                                    samples)
  tss <- as.integer(bed[, 3L])
  expression <- bed[, -(1:4), drop = FALSE]
  coords <- cbind(bed[, 4L], bed[, 1L], tss, tss)
  write_geuvadis_tsv(c("sample_name", samples), file.path(out, "samples.tsv"))
  write_geuvadis_tsv(rbind(c("pheno_name", "chromosome", "start", "end"), coords),
                     file.path(out, "coordinates.tsv"))
  write_geuvadis_tsv(rbind(c("sample_name", bed[, 4L]), cbind(samples, t(expression))),
                     file.path(out, "expression.tsv"))
  write_geuvadis_tsv(rbind(c("sample_name", covars[, 1L]), cbind(samples, t(covars[, -1L]))),
                     file.path(out, "covariates.tsv"))

  pvar <- as.matrix(data.table::fread(paste0(pfile, ".pvar"), skip = "#CHROM", select = 1:5,
                                      colClasses = "character", showProgress = FALSE))
  stopifnot(identical(colnames(pvar), c("#CHROM", "POS", "ID", "REF", "ALT")))
  pos <- as.integer(pvar[, 2L])
  # For each variant, find the first TSS at or above its lower window boundary.
  next_tss <- c(tss, Inf)[findInterval(pos - window, tss, left.open = TRUE) + 1L]
  selected <- which(pvar[, 1L] == "chr18" & next_tss <= pos + window)
  if (!length(selected) || anyDuplicated(pvar[selected, 3L])) {
    stop("Expected nonempty, unique cis genotypes")
  }
  if (any(grepl(",", pvar[selected, 5L], fixed = TRUE))) stop("Multiallelic PGEN site")
  dosages <- write_geuvadis_dosages(paste0(pfile, ".pgen"), pvar, selected, samples, out, reference)
  write_geuvadis_tsv(rbind(c("chromosome", "physical.pos", "marker.ID", "allele2", "allele1"),
                           pvar[dosages$kept, , drop = FALSE]), file.path(out, "variants.tsv"))
  prepare_seconds <- proc.time()[["elapsed"]] - started - dosages$reference_seconds
  reference_seconds <- NULL
  if (reference) {
    started <- proc.time()[["elapsed"]]
    index_geuvadis_reference(out, bed, covars, samples)
    reference_seconds <- dosages$reference_seconds + proc.time()[["elapsed"]] - started
  }

  manifest <- list(
    tensorqtl_commit = tensorqtl_commit,
    asset_hashes = as.list(setNames(geuvadis_assets$sha256, geuvadis_assets$name)),
    samples = length(samples), phenotypes = nrow(bed), variants = length(dosages$kept),
    cis_window = window, covariates = nrow(covars), mean_imputed_dosages = dosages$imputed,
    asset_fetch_verify_seconds = asset_seconds, pgen_prepare_seconds = prepare_seconds,
    reference_format_index_seconds = reference_seconds, reference = reference
  )
  writeLines(jsonlite::toJSON(manifest, auto_unbox = TRUE, pretty = TRUE, digits = NA,
                               null = "null"), file.path(out, "inputs.json"))
  out
}

## ---- geuvadis-prepare-cli
if (sys.nframe() == 0L) {
  usage <- "Usage: Rscript benchmarks/prepare_geuvadis.R WORK_DIR [--genes N] [--window BP] [--reference]"
  args <- commandArgs(trailingOnly = TRUE)
  if (any(args %in% c("--help", "-h"))) {
    cat(usage, "\n", sep = "")
    quit(status = 0L)
  }
  params <- list(work_dir = NULL, genes = 8L, window = 1000000L, reference = FALSE)
  while (length(args)) {
    arg <- args[[1L]]
    args <- args[-1L]
    if (arg == "--reference") {
      params$reference <- TRUE
    } else if (grepl("^--(genes|window)(=|$)", arg)) {
      option <- sub("^--([^=]+).*$", "\\1", arg)
      if (grepl("=", arg, fixed = TRUE)) {
        value <- sub("^[^=]+=", "", arg)
      } else {
        if (!length(args)) stop(usage, call. = FALSE)
        value <- args[[1L]]
        args <- args[-1L]
      }
      if (!grepl("^[+-]?[0-9]+$", value)) stop(usage, call. = FALSE)
      params[[option]] <- as.numeric(value)
    } else {
      if (startsWith(arg, "-") || !is.null(params$work_dir)) stop(usage, call. = FALSE)
      params$work_dir <- arg
    }
  }
  if (is.null(params$work_dir)) stop(usage, call. = FALSE)
  cat(do.call(prepare_geuvadis, params), "\n", sep = "")
}
