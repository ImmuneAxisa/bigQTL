#!/usr/bin/env Rscript
# Set BLAS thread variables before starting this process. The optional CLI is single-threaded.
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Usage: Rscript benchmarks/run_geuvadis.R <prepared directory>")
  inputs <- normalizePath(args[[1L]], mustWork = TRUE)
  manifest <- jsonlite::read_json(file.path(inputs, "inputs.json"))
  profile_method <- Sys.getenv("BIGQTL_BENCH_PROFILE_METHOD")
  profile_output <- Sys.getenv("BIGQTL_BENCH_PROFILE_OUTPUT")
  output <- if (nzchar(profile_method) && nzchar(profile_output)) {
    profile_output
  } else if (nzchar(Sys.getenv("BIGQTL_BENCH_OUTPUT"))) {
    Sys.getenv("BIGQTL_BENCH_OUTPUT")
  } else tempfile("run-", tmpdir = inputs)
  if (file.exists(output)) stop("Benchmark output already exists: ", output)
  dir.create(output)

  positive_int <- function(key, default, minimum = 1L) {
    value <- suppressWarnings(as.integer(Sys.getenv(key, default)))
    if (is.na(value) || value < minimum) stop("Invalid ", key)
    value
  }
  repeats <- positive_int("BIGQTL_BENCH_REPEATS", "5")
  threads <- positive_int("BIGQTL_BENCH_THREADS", "1")
  n_perm <- positive_int("BIGQTL_BENCH_PERMUTATIONS", "1000", 2L)
  nominal_only <- identical(Sys.getenv("BIGQTL_BENCH_NOMINAL_ONLY"), "1")
  map_dosages <- identical(Sys.getenv("BIGQTL_BENCH_MAP_DOSAGES"), "1")
  seed <- 123456L
  cli <- Sys.getenv("FASTQTL_BIN")
  if (nzchar(cli)) {
    cli <- normalizePath(if (file.exists(cli)) cli else Sys.which(cli), mustWork = TRUE)
    if (!manifest$reference) stop("Rerun preparation with --reference to benchmark FastQTL")
  }
  read_input <- function(name) {
    utils::read.delim(file.path(inputs, name), check.names = FALSE, colClasses = "character")
  }

  load_fbm_seconds <- system.time({
    samples <- read_input("samples.tsv")$sample_name
    phenotype <- read_input("expression.tsv")
    covariates <- read_input("covariates.tsv")
    design <- as.data.frame(lapply(covariates[-1L], as.numeric), row.names = covariates$sample_name)
    expr <- as.matrix(phenotype[-1L])
    storage.mode(expr) <- "double"
    map <- read_input("variants.tsv")
    map$physical.pos <- as.integer(map$physical.pos)
    coords <- read_input("coordinates.tsv")
    coords$start <- as.integer(coords$start)
    coords$end <- as.integer(coords$end)
    stopifnot(identical(samples, phenotype$sample_name), identical(samples, rownames(design)),
              identical(coords$pheno_name, colnames(expr)), all(is.finite(expr)),
              all(is.finite(as.matrix(design))),
              qr(cbind(1, design))$rank == ncol(design) + 1L)
    bigpheno <- bigQTL::bigPheno(
      expr, rowData = data.frame(sample_name = samples),
      colData = data.frame(pheno_name = colnames(expr))
    )
    if (map_dosages) {
      if (.Platform$endian != "little") stop("Direct dosage mapping requires a little-endian host")
      backing <- file.path(output, "genotypes")
      stopifnot(file.symlink(file.path(inputs, "dosages.f32"), paste0(backing, ".bk")))
      geno <- bigstatsr::FBM(length(samples), nrow(map), type = "float",
                             backingfile = backing, create_bk = FALSE, is_read_only = TRUE)
    } else {
      geno <- bigstatsr::FBM(length(samples), nrow(map), type = "float",
                             backingfile = file.path(output, "genotypes"))
      read_dosages <- function() {
        dosage_file <- file(file.path(inputs, "dosages.f32"), "rb")
        on.exit(close(dosage_file))
        for (start in seq.int(1L, nrow(map), by = 1024L)) {
          cols <- seq.int(start, min(start + 1023L, nrow(map)))
          n <- length(samples) * length(cols)
          dosage <- readBin(dosage_file, "double", n = n, size = 4L, endian = "little")
          stopifnot(length(dosage) == n, all(is.finite(dosage)))
          geno[, cols] <- matrix(dosage, nrow = length(samples))
        }
        stopifnot(!length(readBin(dosage_file, "double", n = 1L, size = 4L)))
      }
      read_dosages()
    }
    bigsnp <- structure(list(genotypes = geno, fam = data.frame(sample.ID = samples),
                             map = map), class = "bigSNP")
  })[["elapsed"]]
  window <- manifest$cis_window
  tests <- sum(vapply(coords$start, function(tss) {
    sum(abs(map$physical.pos - tss) <= window)
  }, integer(1L)))

  native <- function(mode, save_to = NULL, batch_size = 128L) {
    bigQTL::fastqtl_cis(bigpheno, bigsnp, coords, design,
                       cis_window = window, mode = mode, seed = seed,
                       n_perm = n_perm, threads = threads, output_dir = save_to,
                       batch_size = batch_size)
  }
  legacy <- function(save_to) {
    bigQTL::marginalQTL(bigpheno, bigsnp, coords, design,
                       cis_window = window, do_rint = FALSE, min_snps = 1L,
                       ncores_phenos = threads, output_dir = save_to,
                       engine = "legacy")
  }
  legacy_scan <- function() {
    do.call(rbind, lapply(seq_len(nrow(coords)), function(i) {
      cis <- bigQTL::get_cis_snps(bigsnp, coords$chromosome[i], coords$start[i],
                                  coords$end[i], window)
      if (!length(cis$indices)) return(NULL)
      fit <- bigQTL::test_snps_with_indices(bigsnp, expr[, i], cis$indices, cis$names,
                                           design, seq_along(samples), ncores = 1L)
      cbind(pheno = coords$pheno_name[i], fit)
    }))
  }
  run_cli <- function(mode, save_to) {
    dir.create(save_to)
    result <- file.path(save_to, "results.tsv")
    flags <- if (mode == "nominal") c("--threshold", "1") else c("--permute", n_perm)
    flags <- c("--region", "chr18", "--window", window, "--seed", seed, flags)
    paths <- c("--vcf" = file.path(inputs, "reference.vcf.gz"),
               "--bed" = file.path(inputs, "reference.bed.gz"),
               "--cov" = file.path(inputs, "reference.covariates.txt"),
               "--out" = result, "--log" = file.path(save_to, "fastqtl.log"))
    files <- as.vector(rbind(names(paths), shQuote(paths)))
    console <- file.path(save_to, "console.log")
    status <- system2(cli, c(files, flags, "--silent"), stdout = console, stderr = console)
    if (status != 0L || !file.exists(result)) stop("FastQTL failed. See ", console)
    result
  }

  methods <- list(
    current_nominal_parquet = legacy,
    native_nominal_parquet = function(path) native("nominal", path),
    native_nominal_memory = function(path) native("nominal"),
    native_nominal_unbatched = function(path) native("nominal", batch_size = 1L)
  )
  if (!nominal_only) {
    methods$native_permutation_memory <- function(path) native("permutation")
    methods$native_permutation_parquet <- function(path) native("permutation", path)
  }
  if (threads == 1L) methods$current_nominal_memory <- function(path) legacy_scan()
  if (nzchar(cli)) {
    methods$fastqtl_nominal_cli <- function(path) run_cli("nominal", path)
    if (!nominal_only) methods$fastqtl_permutation_cli <- function(path) run_cli("permutation", path)
  }
  if (nzchar(profile_method)) {
    if (!profile_method %in% names(methods)) stop("Unknown benchmark method: ", profile_method)
    gc()
    rprof_file <- Sys.getenv("BIGQTL_BENCH_RPROF_FILE")
    if (nzchar(rprof_file)) {
      Rprof(rprof_file, interval = 0.01)
      on.exit(Rprof(NULL), add = TRUE)
    }
    elapsed <- system.time(result <- methods[[profile_method]](file.path(output, "profile")))[["elapsed"]]
    if (nzchar(rprof_file)) Rprof(NULL)
    if (nzchar(profile_output)) {
      package_dll <- getLoadedDLLs()[["bigQTL"]][["path"]]
      profile_fields <- c("regression_engine", "regression_engine_version", "n_samples",
                          "covariate_rank", "batch_size", "block_bytes", "output_rows")
      metadata <- if (is.list(result)) result$metadata
      scan <- metadata[intersect(profile_fields, names(metadata))]
      jsonlite::write_json(
        list(elapsed_s = elapsed, fbm_setup_s = load_fbm_seconds,
             nominal_pairs = tests, package_dll = package_dll,
             package_dll_sha256 = digest::digest(file = package_dll, algo = "sha256", serialize = FALSE),
             session = capture.output(print(sessionInfo())), scan = scan),
        file.path(output, "profile.json"), auto_unbox = TRUE, pretty = TRUE
      )
    }
    message("Profiled ", profile_method, " in ", elapsed, " seconds (FBM setup ",
            load_fbm_seconds, " seconds). Output: ", output)
    return(invisible(NULL))
  }
  selection <- Sys.getenv("BIGQTL_BENCH_METHODS")
  if (nzchar(selection)) {
    selected <- trimws(strsplit(selection, ",", fixed = TRUE)[[1L]])
    unknown <- setdiff(selected, names(methods))
    if (length(unknown)) stop("Unavailable benchmark methods: ", paste(unknown, collapse = ", "))
    methods <- methods[unique(selected)]
  }
  # Run once to warm each method, then change method order every repeat.
  set.seed(seed)
  write_csv <- function(data, name) {
    utils::write.csv(data, file.path(output, name), row.names = FALSE)
  }
  linux_io <- function() {
    keys <- c("read_bytes", "write_bytes")
    if (!file.exists("/proc/self/io")) return(rep(NA_real_, length(keys)))
    rows <- strsplit(readLines("/proc/self/io"), ": ", fixed = TRUE)
    counters <- setNames(vapply(rows, `[[`, character(1L), 2L),
                         vapply(rows, `[[`, character(1L), 1L))
    as.numeric(counters[keys])
  }
  measurements <- list()
  check <- list()
  for (iteration in 0:repeats) {
    for (method in sample(names(methods))) {
      path <- file.path(output, paste0(method, "-", iteration))
      message("Repeat ", iteration, " / ", repeats, " ", method)
      gc()
      io_before <- linux_io()
      timing <- system.time(result <- methods[[method]](path))
      io <- linux_io() - io_before
      elapsed <- timing[["elapsed"]]
      cpu <- sum(timing[c("user.self", "sys.self", "user.child", "sys.child")])
      files <- list.files(path, recursive = TRUE, full.names = TRUE)
      measurements[[length(measurements) + 1L]] <- data.frame(
        method = method, repeat_index = iteration, elapsed_s = elapsed, cpu_s = cpu,
        linux_read_bytes = io[1L], linux_write_bytes = io[2L],
        phenotypes_per_s = nrow(coords) / elapsed, cis_pairs_per_s = tests / elapsed,
        output_bytes = sum(file.size(files)), threads = if (grepl("_cli$", method)) 1L else threads
      )
      if (iteration == 1L) check[method] <- list(result)
      if (iteration != 1L) unlink(path, recursive = TRUE)
      write_csv(do.call(rbind, measurements), "timings.csv")
    }
  }

  timings <- do.call(rbind, measurements)
  summary <- do.call(rbind, lapply(split(timings[timings$repeat_index > 0L, ], timings$method[timings$repeat_index > 0L]),
                                   function(x) data.frame(
    method = x$method[1L], median_s = median(x$elapsed_s), min_s = min(x$elapsed_s),
    max_s = max(x$elapsed_s), median_phenotypes_per_s = median(x$phenotypes_per_s),
    median_cis_pairs_per_s = median(x$cis_pairs_per_s), output_bytes = x$output_bytes[1L]
  )))
  write_csv(summary, "summary.csv")
  cli_id <- if (nzchar(cli)) digest::digest(file = cli, algo = "sha256", serialize = FALSE) else NULL
  # This FastQTL build prints its help and version with exit status 1.
  cli_version <- if (nzchar(cli)) {
    grep("Version", suppressWarnings(system2(cli, "--help", stdout = TRUE, stderr = TRUE)), value = TRUE)
  } else NULL
  manifest$fbm_setup_seconds <- load_fbm_seconds
  manifest$nominal_pairs <- tests
  manifest$methods <- names(methods)
  manifest$map_dosages <- map_dosages
  manifest$permutations <- if (any(grepl("_permutation_", names(methods)))) n_perm else 0L
  manifest$repeats_excluding_warmup <- repeats
  manifest$seed <- seed
  manifest$threads <- threads
  package_dll <- getLoadedDLLs()[["bigQTL"]][["path"]]
  manifest$bigqtl_library_sha256 <- digest::digest(file = package_dll, algo = "sha256", serialize = FALSE)
  manifest$fastqtl_sha256 <- cli_id
  manifest$fastqtl_version <- cli_version
  manifest$host <- as.list(Sys.info()[c("sysname", "release", "machine")])
  if (file.exists("/proc/cpuinfo")) {
    manifest$cpu_model <- unique(sub("^model name\\s*:\\s*", "",
                                 grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)))
  }
  if (file.exists("/proc/meminfo")) manifest$system_memory <- readLines("/proc/meminfo", n = 1L)
  manifest$blas_env <- as.list(Sys.getenv(c("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")))
  manifest$session <- capture.output(print(sessionInfo()))
  jsonlite::write_json(manifest, file.path(output, "run.json"), auto_unbox = TRUE, pretty = TRUE)

  legacy_parquet <- function(result) {
    nominal <- as.data.frame(result$stepwise)
    if ("pheno" %in% names(nominal)) return(nominal)
    files <- Sys.glob(file.path(result$stepwise_dir, "*", "part-0.parquet"))
    do.call(rbind, lapply(files, function(path) {
      cbind(pheno = sub("^pheno=", "", basename(dirname(path))), arrow::read_parquet(path))
    }))
  }
  native_nominal <- check$native_nominal_memory$nominal

  nominal_compare <- function(other, label, abs_tol = 1e-6, rel_tol = 1e-5, log_tol = 1e-3) {
    key <- function(x) paste(x$pheno, x$snp)
    native_key <- key(native_nominal)
    other_key <- key(other)
    paired <- match(native_key, other_key)
    present <- !is.na(paired)
    x <- native_nominal[present, ]
    y <- other[paired[present], ]
    beta <- abs(x$beta - y$beta)
    se <- abs(x$se - y$se)
    delta_log <- abs(log10(x$pvalue) - log10(y$pvalue))
    finite <- all(is.finite(c(beta, se, delta_log)))
    identical_pairs <- all(present) && length(native_key) == length(other_key) &&
      !anyDuplicated(native_key) && !anyDuplicated(other_key)
    data.frame(
      comparator = label, pairs = nrow(other), matched = sum(present),
      max_abs_beta = if (length(beta)) max(beta) else NA_real_,
      max_abs_se = if (length(se)) max(se) else NA_real_,
      max_abs_log10_p = if (length(delta_log)) max(delta_log) else NA_real_,
      pass = identical_pairs && finite && all(beta <= abs_tol + rel_tol * abs(y$beta)) &&
        all(se <= abs_tol + rel_tol * abs(y$se)) && all(delta_log <= log_tol)
    )
  }
  comparison <- NULL
  if (!is.null(native_nominal)) {
    nominal_results <- list(
      native_nominal_parquet = function(x) as.data.frame(x$nominal),
      native_nominal_unbatched = function(x) x$nominal,
      current_nominal_parquet = legacy_parquet,
      current_nominal_memory = identity,
      fastqtl_nominal_cli = function(x) read.delim(x, header = FALSE,
                             col.names = c("pheno", "snp", "distance", "ma_samples",
                                           "ma_count", "maf", "pvalue", "beta", "se"))
    )
    comparators <- intersect(names(nominal_results), names(check))
    comparison <- do.call(rbind, lapply(comparators, function(method) {
      nominal_compare(nominal_results[[method]](check[[method]]), method)
    }))
  }

  native_leads <- check$native_permutation_memory$lead
  parquet_leads <- check$native_permutation_parquet$lead
  if (!is.null(native_leads) && !is.null(parquet_leads)) {
    stopifnot(identical(native_leads, parquet_leads))
  }
  if (is.null(native_leads)) native_leads <- parquet_leads
  if (!is.null(native_leads)) write_csv(native_leads, "native_permutation_leads.csv")
  compare_permutation <- !is.null(check$fastqtl_permutation_cli) && !is.null(native_leads)
  if (compare_permutation) {
    cli_perm <- read.delim(check$fastqtl_permutation_cli, header = FALSE,
                          col.names = c("pheno", "n_cis", "shape1", "shape2", "effective_df", "p_effective",
                                        "snp", "distance", "ma_samples", "ma_count", "maf", "ref_factor",
                                        "pvalue", "beta", "se", "p_emp2", "p_beta"))
    cols <- c("pheno", "snp", "n_cis", "pvalue", "p_emp2", "p_beta", "effective_df",
              "shape1", "shape2")
    paired <- merge(native_leads[, cols], cli_perm[, cols], by = "pheno",
                    all = TRUE, suffixes = c("_native", "_cli"))
    paired$lead_match <- paired$snp_native == paired$snp_cli
    paired$cis_count_match <- paired$n_cis_native == paired$n_cis_cli
    paired$abs_log10_p <- abs(log10(paired$pvalue_native) - log10(paired$pvalue_cli))
    paired$abs_log10_p_beta <- abs(log10(paired$p_beta_native) - log10(paired$p_beta_cli))
    paired$abs_p_emp2 <- abs(paired$p_emp2_native - paired$p_emp2_cli)
    write_csv(paired, "permutation_comparison.csv")
  }
  print(summary, row.names = FALSE)
  if (!is.null(comparison)) {
    write_csv(comparison, "nominal_comparison.csv")
    print(comparison, row.names = FALSE)
  }
  message("Reports and first timed run outputs: ", output)
  if (!all(comparison$pass)) stop("Nominal parity gate failed. See nominal_comparison.csv")
  if (compare_permutation && !isTRUE(all(paired$lead_match & paired$cis_count_match &
                                 paired$abs_log10_p <= 1e-3))) {
    stop("Permutation lead parity gate failed. See permutation_comparison.csv")
  }
}

main()
