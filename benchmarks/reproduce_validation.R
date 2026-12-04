#!/usr/bin/env Rscript
# Called by reproduce_validation.sh. Never executed while knitting the vignette.
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  usage <- paste(
    "Usage: bash benchmarks/reproduce_validation.sh --work-dir DIR",
    "  [--data-dir DIR] [--profile smoke|standard|full|historical]",
    "  [--skip-install] [--prepare-only] [--dry-run]",
    "R >=4.2 and Linux x86_64. Python >=3.9 is used only by the optional",
    "fresh-process timing/RSS profilers. --dry-run lists commands without",
    "installing, downloading, preparing or running any benchmark.", sep = "\n")
  if (any(args %in% c("--help", "-h"))) { cat(usage, "\n"); return(invisible(NULL)) }
  opt <- list(work_dir = NULL, data_dir = NULL, profile = "standard",
              skip_install = FALSE, prepare_only = FALSE, dry_run = FALSE)
  while (length(args)) {
    key <- sub("^--", "", args[[1L]])
    key <- gsub("-", "_", key, fixed = TRUE)
    if (!key %in% names(opt)) stop(usage)
    if (key %in% c("skip_install", "prepare_only", "dry_run")) {
      opt[[key]] <- TRUE; args <- args[-1L]
    } else {
      if (length(args) < 2L) stop("Missing value for ", args[[1L]])
      opt[[key]] <- args[[2L]]; args <- args[-c(1L, 2L)]
    }
  }
  if (is.null(opt$work_dir) || !opt$profile %in% c("smoke", "standard", "full", "historical")) stop(usage)
  absolute <- function(path) {
    path <- path.expand(path)
    if (!startsWith(path, "/")) path <- file.path(getwd(), path)
    normalizePath(path, mustWork = FALSE)
  }
  work <- absolute(opt$work_dir)
  data <- absolute(if (is.null(opt$data_dir)) file.path(work, "data") else opt$data_dir)
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  root <- dirname(dirname(normalizePath(script)))
  out <- Sys.getenv("BIGQTL_VALIDATION_OUTPUT")
  if (!nzchar(out)) stop("Run this workflow through reproduce_validation.sh")
  setwd(root)
  tools <- file.path(work, "tools")
  rlib <- file.path(work, "r-library")
  records <- list()
  have_json <- requireNamespace("jsonlite", quietly = TRUE)
  if (!opt$dry_run && (!have_json || !requireNamespace("digest", quietly = TRUE))) {
    stop("Missing R dependencies; omit --skip-install or install jsonlite/digest")
  }
  sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
  capture <- function(command, args) paste(system2(command, shQuote(args), stdout = TRUE), collapse = "\n")
  manifest <- list(profile = opt$profile, dry_run = opt$dry_run,
                   source_head = capture("git", c("rev-parse", "HEAD")),
                   source_status = capture("git", c("status", "--short")),
                   host = as.list(Sys.info()), R = R.version.string, data_dir = data)
  if (requireNamespace("digest", quietly = TRUE)) {
    scripts <- c(list.files("benchmarks", "[.](R|py|sh)$", full.names = TRUE),
                 "inst/extdata/qtl-validation/benchmark_calls.R")
    manifest$scripts <- as.list(setNames(vapply(scripts, sha, ""), scripts))
  }
  save_manifest <- function() {
    manifest$steps <- records
    if (have_json) jsonlite::write_json(manifest, file.path(out, "workflow.json"),
                                       auto_unbox = TRUE, pretty = TRUE)
  }
  run <- function(label, command, args = character(), settings = character()) {
    log <- file.path(out, sprintf("%02d-%s.log", length(records), label))
    entry <- list(label = label, command = c(command, as.character(args)),
                  cwd = root, log = log, settings = as.list(settings))
    records[[length(records) + 1L]] <<- entry
    save_manifest()
    cat(label, ": ", paste(shQuote(c(command, args)), collapse = " "), "\n", sep = "")
    if (opt$dry_run) return(invisible(NULL))
    environment <- if (length(settings)) paste0(names(settings), "=", shQuote(settings)) else character()
    status <- system2(command, shQuote(as.character(args)), stdout = log, stderr = log,
                      env = environment)
    records[[length(records)]]$exit_status <<- status
    save_manifest()
    if (status != 0L) stop(label, " failed; inspect ", log, "\n",
                           paste(tail(readLines(log, warn = FALSE), 15L), collapse = "\n"))
  }
  # The shell bootstrap runs before JSON/digest are guaranteed to be installed.
  if (!opt$skip_install) {
    records[[1L]] <- list(label = "r-dependencies", command = c("Rscript", "benchmarks/install_validation_deps.R", rlib),
                         log = file.path(out, "00-r-dependencies.log"),
                         exit_status = if (opt$dry_run) NULL else 0L)
    run("install-bigqtl", "R", c("CMD", "INSTALL", "--no-docs", paste0("--library=", rlib), root))
  }
  run("r-versions", "Rscript", c("-e", 'stopifnot(getRversion() >= "4.2", arrow::arrow_with_parquet()); library(bigQTL); print(sessionInfo())'))
  current_lib <- if (opt$dry_run) rlib else dirname(find.package("bigQTL"))
  manifest$current_library <- current_lib
  if (!opt$dry_run) manifest$current_library_sha256 <- sha(file.path(current_lib, "bigQTL/libs/bigQTL.so"))
  fastqtl_commit <- "3af620bac046b6e4ec06e26c95c7135e6d415c80"
  tool_files <- list(
    fastQTL.static = c("bin/fastQTL.static", "d09fa0746561d6371c95ca44f12f34e014f849f38a9c636e8edcf8920e635ae7"),
    bgzip = c("lib/Tabix/bgzip", "f45d29d30864019299f643527bfcf5581d523d1aeea1b4141cf8a3bc79103b13"),
    tabix = c("lib/Tabix/tabix", "c5eb51dec22bab1855d3dd771bbfabf373433ddcf3327d65339882db23325358"))
  download <- function(url, path, checksum) {
    cat("Verified download: ", url, " -> ", path, "\n", sep = "")
    if (opt$dry_run) return(invisible(NULL))
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    if (!file.exists(path)) {
      partial <- paste0(path, ".part")
      utils::download.file(url, partial, mode = "wb", quiet = TRUE)
      if (sha(partial) != checksum) stop("SHA256 mismatch: ", url)
      if (!file.rename(partial, path)) stop("Cannot finalize ", path)
    }
    if (sha(path) != checksum) stop("SHA256 mismatch: ", path)
  }
  options(timeout = max(1200, getOption("timeout")))
  for (name in names(tool_files)) {
    info <- tool_files[[name]]
    download(paste0("https://raw.githubusercontent.com/francois-a/fastqtl/", fastqtl_commit, "/", info[1L]),
             file.path(tools, name), info[2L])
    if (!opt$dry_run) Sys.chmod(file.path(tools, name), "0755")
  }
  archive <- file.path(tools, "plink2.zip")
  download("https://github.com/chrchang/plink-ng/releases/download/v2.0.0-b.1.5/plink2_linux_x86_64.zip", archive,
           "7565933c1598937cb6bc610461eb5f3b90b6ae786ea09a14ab4ff08b24134051")
  if (!opt$dry_run) {
    if (!file.exists(file.path(tools, "plink2"))) utils::unzip(archive, files = "plink2", exdir = tools)
    if (sha(file.path(tools, "plink2")) != "6383e2c71afd3511f83fe73e51733c29fe5fa5f50e09b46defab783efa0d09b3") stop("PLINK SHA256 mismatch")
    Sys.chmod(file.path(tools, "plink2"), "0755")
    manifest$tool_sha256 <- as.list(setNames(vapply(file.path(tools, c(names(tool_files), "plink2")), sha, ""), c(names(tool_files), "plink2")))
  }
  Sys.setenv(PATH = paste(tools, Sys.getenv("PATH"), sep = .Platform$path.sep),
             FASTQTL_BIN = file.path(tools, "fastQTL.static"))
  rrun <- function(label, file, args = character(), settings = character()) run(label, "Rscript", c(file.path(root, "benchmarks", file), args), settings)
  run("plink-version", file.path(tools, "plink2"), "--version")
  rrun("prepare-eight", "prepare_geuvadis.R", c(data, "--reference"))
  panel <- file.path(data, "genes-8-window-1000000")
  cache <- file.path(data, "genes-301-window-1000000")
  if (opt$profile %in% c("full", "historical")) rrun("prepare-chr18", "prepare_geuvadis.R", c(data, "--genes", "301"))
  if (opt$prepare_only) { save_manifest(); cat("Prepared inputs: ", panel, "\nReports: ", out, "\n", sep = ""); return(invisible(NULL)) }
  if (opt$profile == "historical") run("python-profiler-version", "python3", c("-c", 'import sys; assert sys.version_info >= (3,9); print(sys.version)'))
  perms <- if (opt$profile == "smoke") "32" else "1000"
  Sys.setenv(BIGQTL_BENCH_THREADS = "1", BIGQTL_BENCH_MAP_DOSAGES = "1", BIGQTL_BENCH_NOMINAL_ONLY = "0",
             BIGQTL_BENCH_PROFILE_METHOD = "", BIGQTL_BENCH_PROFILE_OUTPUT = "", BIGQTL_BENCH_RPROF_FILE = "",
             BIGQTL_BENCH_REPEATS = if (opt$profile == "smoke") "1" else "5", BIGQTL_BENCH_PERMUTATIONS = perms,
             BIGQTL_PLINK_REPEATS = if (opt$profile == "smoke") "1" else "3", BIGQTL_PLINK_PERMUTATIONS = perms,
             BIGQTL_JOINT_REPEATS = "3")
  manifest$thread_settings <- as.list(Sys.getenv(c("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "ARROW_NUM_THREADS")))
  rrun("fastqtl-nominal-agreement", "compare_fastqtl_current.R", c(panel, file.path(tools, "fastQTL.static"), file.path(out, "fastqtl-nominal")))
  rrun("fastqtl-timings", "run_geuvadis.R", panel,
       c(BIGQTL_BENCH_METHODS = "native_nominal_memory,native_nominal_parquet,current_nominal_parquet,fastqtl_nominal_cli,native_permutation_memory,fastqtl_permutation_cli",
         BIGQTL_BENCH_OUTPUT = file.path(out, "fastqtl-timings")))
  pfile <- file.path(data, "assets/GEUVADIS.445_samples.GRCh38.20170504.maf01.filtered.nodup.chr18")
  rrun("plink-comparison", "run_plink_geuvadis.R", c(panel, pfile, file.path(tools, "plink2"), file.path(out, "plink")))
  rrun("plink-input-dosages", "check_plink_dosages.R", c(panel, file.path(out, "plink/panel"), file.path(out, "plink-dosages.json")))
  joint <- function(leads, target, legacy, native) {
    args <- c(cache, leads, target, legacy)
    rrun(paste0(basename(target), "-screen"), "run_joint_geuvadis.R", args)
    rrun(paste0(basename(target), "-timings"), "run_joint_geuvadis.R", c(args, native))
  }
  if (opt$profile == "full") {
    rrun("chr18-nominal", "run_geuvadis.R", cache,
         c(FASTQTL_BIN = "", BIGQTL_BENCH_NOMINAL_ONLY = "1", BIGQTL_BENCH_REPEATS = "3",
           BIGQTL_BENCH_METHODS = "native_nominal_memory,native_nominal_parquet,current_nominal_parquet",
           BIGQTL_BENCH_OUTPUT = file.path(out, "chr18-nominal")))
    joint(file.path(out, "chr18-nominal/native_nominal_parquet-1/fastqtl/lead.parquet"), file.path(out, "joint-current"), current_lib, current_lib)
  }
  if (opt$profile == "historical") {
    commits <- c(initial = "dac84cd05ffabf6182eec2a605f87034c1ddbb1f", `initial-harness` = "1b77908b62b57cc60bddc606a3ed6793a13a5dba",
                 univlinreg = "bb0465620b36d3bbf7dcf274aa1ff5ce2ab521b0", `univlinreg-harness` = "fe00232d9bcadf7dcc02a98c9c6ec7575e777224",
                 `pre-arrow` = "75344eb585791ffd7192ca4baf9ba116f0fdb83e", arrow = "39daea9ab3573bbeb54312657e6ebca7551eb232",
                 joint = "1063be3ab3169c950752678a39a69ce70027b792", `plink-recorded` = "6f9825bd9504f195e3887055dd1fde73ef1f40c6")
    sources <- setNames(file.path(work, "sources", commits), names(commits))
    libs <- setNames(file.path(work, "archive-libraries", commits), names(commits))
    manifest$archived_builds <- as.list(commits)
    for (name in names(commits)) {
      source <- sources[[name]]
      if (!dir.exists(source)) {
        tar <- paste0(source, ".tar")
        if (!opt$dry_run) dir.create(dirname(source), recursive = TRUE, showWarnings = FALSE)
        run(paste0("archive-", name), "git", c("archive", "--format=tar", paste0("--output=", tar), commits[[name]]))
        if (!opt$dry_run) {
          staging <- paste0(source, ".partial")
          unlink(staging, recursive = TRUE); dir.create(staging)
          utils::untar(tar, exdir = staging)
          if (!file.rename(staging, source)) stop("Cannot finalize source snapshot")
          unlink(tar)
        }
      }
      if (endsWith(name, "harness")) next
      if (!opt$dry_run) dir.create(libs[[name]], recursive = TRUE, showWarnings = FALSE)
      run(paste0("install-", name), "R", c("CMD", "INSTALL", "--no-docs", paste0("--library=", libs[[name]]), source))
    }
    for (name in c("initial", "univlinreg")) run(paste0("historical-fastqtl-", name), "Rscript",
      c(file.path(sources[[paste0(name, "-harness")]], "benchmarks/run_geuvadis.R"), panel),
      c(R_LIBS = libs[[name]], BIGQTL_BENCH_METHODS = ""))
    # Keep the original standard-library Python timing/RSS harness unchanged.
    arrow_out <- file.path(out, "historical-arrow")
    run("historical-arrow", "python3", c(file.path(root, "benchmarks/run_arrow_output.py"), cache,
         "--old-library", libs[["pre-arrow"]], "--new-library", libs[["arrow"]], "--rscript", Sys.which("Rscript"),
         "--work-dir", arrow_out, "--report", file.path(out, "historical-arrow.json")))
    joint(file.path(arrow_out, "1-old_native/profile/fastqtl/lead.parquet"), file.path(out, "joint-historical"), libs[["arrow"]], libs[["joint"]])
    rrun("historical-fastqtl-nominal", "compare_fastqtl_current.R", c(panel, file.path(tools, "fastQTL.static"), file.path(out, "fastqtl-nominal-historical")), c(R_LIBS = libs[["plink-recorded"]]))
    rrun("historical-plink", "run_plink_geuvadis.R", c(panel, pfile, file.path(tools, "plink2"), file.path(out, "plink-historical")), c(R_LIBS = libs[["plink-recorded"]]))
  }
  save_manifest()
  cat(if (opt$dry_run) "Dry run only; no benchmarks executed.\n" else "Finished.\n", "Reports and logs: ", out, "\n", sep = "")
}
if (sys.nframe() == 0L) main()
