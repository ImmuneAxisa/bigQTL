#!/usr/bin/env Rscript

## ---- plink-dosages
check_plink_dosages <- function(prepared, panel_prefix, report) {
  variants <- read.delim(file.path(prepared, "variants.tsv"), colClasses = "character")
  samples <- read.delim(file.path(prepared, "samples.tsv"), colClasses = "character")$sample_name
  psam <- read.delim(paste0(panel_prefix, ".psam"), check.names = FALSE, colClasses = "character")
  if (!length(samples) || anyNA(samples) || anyDuplicated(samples) ||
      !identical(samples, psam[["#IID"]])) {
    stop("PLINK panel sample order differs from the dosage cache")
  }
  pvar <- data.table::fread(paste0(panel_prefix, ".pvar"), skip = "#CHROM",
                            select = c("ID", "REF", "ALT"), colClasses = "character",
                            showProgress = FALSE)
  ids <- variants$marker.ID
  lookup <- match(ids, pvar$ID)
  if (!length(ids) || nrow(pvar) != length(ids) || anyDuplicated(ids) ||
      anyDuplicated(pvar$ID) || anyNA(lookup)) {
    stop("PLINK panel variants differ from the dosage cache")
  }
  if (!identical(variants$allele2, pvar$REF[lookup]) ||
      !identical(variants$allele1, pvar$ALT[lookup]) || any(grepl(",", pvar$ALT, fixed = TRUE))) {
    stop("PLINK panel REF or ALT alleles differ from the dosage cache")
  }

  path <- file.path(prepared, "dosages.f32")
  n <- length(samples)
  value_count <- as.double(n) * length(ids)
  if (!isTRUE(file.size(path) == 4 * value_count)) stop("Unexpected dosage cache size: ", path)
  binary <- file(path, "rb")
  on.exit(close(binary))
  pgen <- pgenlibr::NewPgen(paste0(panel_prefix, ".pgen"), raw_sample_ct = n)
  on.exit(pgenlibr::ClosePgen(pgen), add = TRUE)
  stopifnot(pgenlibr::GetVariantCt(pgen) == length(ids))

  non_integral <- 0
  for (start in seq.int(1L, length(ids), by = 1024L)) {
    chunk <- seq.int(start, min(start + 1023L, length(ids)))
    cached <- readBin(binary, "double", n * length(chunk), size = 4L, endian = "little")
    dim(cached) <- c(n, length(chunk))
    decoded <- pgenlibr::ReadList(pgen, lookup[chunk])
    same <- decoded == cached
    mismatches <- which(colSums(!same | is.na(same)) > 0L)
    if (length(mismatches)) stop("Unequal ALT dosages for ", ids[chunk[mismatches[[1L]]]])
    non_integral <- non_integral + sum(decoded != round(decoded))
  }

  result <- list(samples = n, variants = length(ids), exact_equal_values = value_count,
                 non_integral_values = non_integral,
                 dosages_f32_sha256 = digest::digest(file = path, algo = "sha256"))
  writeLines(jsonlite::toJSON(result, auto_unbox = TRUE, pretty = TRUE), report)
  result
}

## ---- plink-dosages-cli
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3L) {
    stop("Usage: Rscript benchmarks/check_plink_dosages.R PREPARED PANEL_PREFIX REPORT", call. = FALSE)
  }
  print(check_plink_dosages(args[[1L]], args[[2L]], args[[3L]]))
}
