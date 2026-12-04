# Usage: Rscript benchmarks/run_joint_geuvadis.R CACHE MARGINAL_LEADS OUTPUT
#   BASELINE_LIBRARY [NATIVE_LIBRARY]
# Without NATIVE_LIBRARY, discover the benchmark features and write selection.json.
# Set all BLAS/OpenMP thread counts to one in the calling environment.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(4L, 5L, 7L))
cache <- normalizePath(args[[1L]])
leads_path <- normalizePath(args[[2L]])
dir.create(args[[3L]], recursive = TRUE, showWarnings = FALSE)
output <- normalizePath(args[[3L]])
baseline <- normalizePath(args[[4L]])
selection_path <- file.path(output, "selection.json")
native <- if (length(args) >= 5L) normalizePath(args[[5L]])
if (length(args) == 4L || (length(args) == 7L && args[[6L]] == "legacy")) {
  .libPaths(c(baseline, .libPaths()))
} else {
  .libPaths(c(native, .libPaths()))
}

load_inputs <- function(cache) {
  read_input <- function(name) {
    utils::read.delim(file.path(cache, name), check.names = FALSE,
                      colClasses = "character")
  }
  setup <- system.time({
    manifest <- jsonlite::read_json(file.path(cache, "inputs.json"))
    samples <- read_input("samples.tsv")$sample_name
    phenotype <- read_input("expression.tsv")
    expression <- as.matrix(phenotype[-1L])
    storage.mode(expression) <- "double"
    covariates <- read_input("covariates.tsv")
    design <- as.data.frame(lapply(covariates[-1L], as.numeric),
                            row.names = covariates$sample_name)
    map <- read_input("variants.tsv")
    map$physical.pos <- as.integer(map$physical.pos)
    coords <- read_input("coordinates.tsv")
    coords$start <- as.integer(coords$start)
    coords$end <- as.integer(coords$end)
    stopifnot(.Platform$endian == "little", identical(samples, phenotype$sample_name),
              identical(samples, rownames(design)),
              identical(coords$pheno_name, colnames(expression)))
    backing <- tempfile("geuvadis-dosages")
    stopifnot(file.symlink(file.path(cache, "dosages.f32"), paste0(backing, ".bk")))
    geno <- bigstatsr::FBM(length(samples), nrow(map), type = "float",
                          backingfile = backing, create_bk = FALSE, is_read_only = TRUE)
    bigsnp <- structure(list(genotypes = geno, fam = data.frame(sample.ID = samples),
                             map = map), class = "bigSNP")
    bigpheno <- bigQTL::bigPheno(expression, rowData = data.frame(sample_name = samples),
                                 colData = data.frame(pheno_name = colnames(expression)))
  })[["elapsed"]]
  list(manifest = manifest, samples = samples, design = design, coords = coords,
       bigsnp = bigsnp, bigpheno = bigpheno, expression = expression, setup = setup)
}

threshold <- 1e-3
max_steps <- 5L
min_snps <- 20L

discover <- function(input) {
  rank <- arrow::read_parquet(leads_path)
  rank <- rank[order(rank$pvalue, rank$pheno), ]
  candidates <- head(rank$pheno, 40L)
  screened <- list()
  successful <- character()
  elapsed <- system.time({
    for (phenotype in candidates) {
      coord <- input$coords[match(phenotype, input$coords$pheno_name), ]
      cis <- bigQTL::get_cis_snps(input$bigsnp, coord$chromosome, coord$start,
                                  coord$end, input$manifest$cis_window)
      stopifnot(length(cis$indices) >= min_snps)
      y <- bigQTL:::rint(input$expression[, phenotype])
      rows <- seq_along(input$samples)
      step0 <- bigQTL::test_snps_with_indices(input$bigsnp, y, cis$indices,
                                             cis$names, input$design, rows)
      step0$step <- 0L
      step0$conditioning_snps <- NA_character_
      fit <- bigQTL:::run_stepwise(
        step0, input$bigsnp, y, cis$indices, cis$names, input$design, rows,
        pval_threshold = threshold, max_steps = max_steps, ncores = 1L,
        pheno = phenotype
      )
      passing <- vapply(fit$stepwise_tables, function(table) {
        min(table$pvalue, na.rm = TRUE)
      }, numeric(1L))
      screened[[phenotype]] <- list(
        marginal_screen_p = rank$pvalue[match(phenotype, rank$pheno)],
        cis_variants = length(cis$indices),
        selected = data.frame(variant = fit$conditioning_snps,
                              pvalue = head(passing, length(fit$conditioning_snps))),
        stepwise_pair_rows = sum(vapply(fit$stepwise_tables, nrow, integer(1L))),
        selected_count = length(fit$conditioning_snps)
      )
      message(phenotype, " selected ", length(fit$conditioning_snps),
              " in ", length(cis$indices), " cis variants")
      if (length(fit$conditioning_snps) >= 2L) successful <- c(successful, phenotype)
      if (length(successful) == 4L) break
    }
  })[["elapsed"]]
  stopifnot(length(successful) == 4L)
  jsonlite::write_json(
    list(rule = paste("Sort cached single-SNP nominal leads by p value and phenotype ID.",
                      "Scan up to 40 candidates with the legacy stepwise joint model and RINT.",
                      "Keep the first four phenotypes with at least two selected variants."),
         parameters = list(pval_threshold = threshold, max_steps = max_steps,
                           min_snps = min_snps, do_rint = TRUE),
         cache = input$manifest, ranking_file = basename(leads_path),
         ranking_file_md5 = unname(tools::md5sum(leads_path)),
         baseline_library = baseline,
         baseline_library_md5 = unname(tools::md5sum(file.path(
           baseline, "bigQTL", "libs", paste0("bigQTL", .Platform$dynlib.ext)
         ))),
         setup_seconds = input$setup, screen_seconds = elapsed,
         screened = screened, selected_features = successful),
    selection_path, auto_unbox = TRUE, digits = 17, pretty = TRUE
  )
}

if (length(args) == 4L) {
  discover(load_inputs(cache))
  quit(save = "no")
}

library_identity <- function(lib) {
  path <- file.path(lib, "bigQTL")
  files <- c(binary = file.path("libs", paste0("bigQTL", .Platform$dynlib.ext)),
             r_database = file.path("R", "bigQTL.rdb"))
  hashes <- vapply(file.path(path, files), function(file) {
    sub(" .*", "", system2("sha256sum", shQuote(file), stdout = TRUE))
  }, character(1L))
  list(path = lib, sha256 = setNames(as.list(hashes), names(files)))
}

selection <- jsonlite::read_json(selection_path, simplifyVector = TRUE)
features <- selection$selected_features

if (length(args) == 7L) {
  engine <- args[[6L]]
  run_name <- args[[7L]]
  arrow::set_cpu_count(1L)
  input <- load_inputs(cache)
  coords <- input$coords[match(features, input$coords$pheno_name), ]
  run_path <- file.path(output, run_name)
  stopifnot(!dir.exists(run_path))
  invisible(gc())
  run_warnings <- character()
  elapsed <- system.time({
    result <- withCallingHandlers(
      bigQTL::run_conditional_qtl(
        input$bigpheno, input$bigsnp, coords, input$design,
        cis_window = input$manifest$cis_window, do_conditioning = TRUE,
        pval_threshold = threshold, max_steps = max_steps, do_allbutone = TRUE,
        do_rint = TRUE, min_snps = min_snps, ncores = 1L, ncores_phenos = 1L,
        output_dir = run_path, engine = engine
      ),
      warning = function(warning) {
        run_warnings <<- c(run_warnings, conditionMessage(warning))
        invokeRestart("muffleWarning")
      }
    )
  })
  stopifnot(!is.null(result$stepwise), !is.null(result$allbutone))
  paths <- vapply(c(result$stepwise_dir, result$allbutone_dir), function(path) {
    substring(normalizePath(path), nchar(run_path) + 2L)
  }, character(1L))
  stopifnot(length(paths) == 2L)
  file_sizes <- vapply(c(result$stepwise_dir, result$allbutone_dir), function(path) {
    sum(file.size(list.files(path, pattern = "[.]parquet$", recursive = TRUE,
                             full.names = TRUE)))
  }, numeric(1L))
  jsonlite::write_json(
    list(engine = engine, elapsed = unname(elapsed[["elapsed"]]),
         user = unname(elapsed[["user.self"]]), system = unname(elapsed[["sys.self"]]),
         setup = input$setup, arrow_threads = arrow::cpu_count(),
         warnings = as.list(run_warnings),
         stepwise_path = paths[[1L]], allbutone_path = paths[[2L]],
         stepwise_bytes = file_sizes[[1L]], allbutone_bytes = file_sizes[[2L]]),
    file.path(output, paste0(run_name, ".json")), auto_unbox = TRUE, digits = 17
  )
  quit(save = "no")
}

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
run_worker <- function(engine, name, keep) {
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    shQuote(c(script, cache, leads_path, output, baseline, native, engine, name))
  )
  stopifnot(status == 0L)
  result <- jsonlite::read_json(file.path(output, paste0(name, ".json")))
  message(name, " ran in ", result$elapsed, " seconds")
  if (!keep) unlink(file.path(output, name), recursive = TRUE)
  result
}

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
           BLIS_NUM_THREADS = "1", ARROW_NUM_THREADS = "1")
set.seed(20261204)
n_reps <- as.integer(Sys.getenv("BIGQTL_JOINT_REPEATS", "3"))
stopifnot(length(n_reps) == 1L, !is.na(n_reps), n_reps >= 1L)
runs <- list()
for (replicate in seq.int(0L, n_reps)) {
  for (engine in sample(c("legacy", "fastqtl"))) {
    run_name <- paste0("rep-", replicate, "-", engine)
    runs[[run_name]] <- run_worker(engine, run_name, keep = replicate == n_reps)
  }
}

read_stage <- function(engine, stage) {
  run_name <- paste0("rep-", n_reps, "-", engine)
  path <- runs[[run_name]][[paste0(stage, "_path")]]
  as.data.frame(arrow::open_dataset(file.path(output, run_name, path)))
}

model_keys <- function(table, index) {
  conditioning <- table$conditioning_snps
  conditioning[is.na(conditioning)] <- ""
  paste(table$pheno, table[[index]], conditioning, table$snp, sep = "|")
}

fit_stats <- c("beta", "se", "t_stat", "pvalue")
compare <- function(stage, index) {
  legacy <- read_stage("legacy", stage)
  native <- read_stage("fastqtl", stage)
  legacy_keys <- model_keys(legacy, index)
  native_keys <- model_keys(native, index)
  stopifnot(!anyDuplicated(legacy_keys), !anyDuplicated(native_keys),
            setequal(legacy_keys, native_keys))
  native <- native[match(legacy_keys, native_keys), ]
  counts <- list(rows = nrow(native), columns = as.list(fit_stats))
  counts$feature_rows <- as.list(table(native$pheno))
  matching_estimable <- is.finite(legacy$beta) & is.finite(native$beta) &
    is.finite(legacy$se) & is.finite(native$se) & legacy$se > 0 & native$se > 0 &
    is.finite(legacy$t_stat) & is.finite(native$t_stat) &
    is.finite(legacy$pvalue) & is.finite(native$pvalue)
  excluded <- !matching_estimable
  counts$estimable_in_both <- sum(matching_estimable)
  counts$excluded_by_feature <- as.list(table(native$pheno[excluded]))
  counts$excluded_conditioning_variants <- sum(vapply(which(excluded), function(i) {
    conditioning <- native$conditioning_snps[[i]]
    !is.na(conditioning) &&
      native$snp[[i]] %in% strsplit(conditioning, ";", fixed = TRUE)[[1L]]
  }, logical(1L)))
  stats <- lapply(fit_stats, function(stat) {
    a <- legacy[[stat]]
    b <- native[[stat]]
    both <- matching_estimable
    list(compared = sum(both), native_only_nonfinite = sum(is.finite(a) & !is.finite(b)),
         legacy_only_nonfinite = sum(!is.finite(a) & is.finite(b)),
         both_nonfinite = sum(!is.finite(a) & !is.finite(b)),
         max_abs_difference = max(abs(a[both] - b[both])),
         max_abs_log10_p_difference = if (stat == "pvalue") {
           positive <- both & a > 0 & b > 0
           max(abs(log10(a[positive]) - log10(b[positive])))
         } else NULL)
  })
  names(stats) <- fit_stats
  list(counts = counts, stats = stats, excluded = native[excluded, ], native = native)
}

stepwise <- compare("stepwise", "step")
allbutone <- compare("allbutone", "indep")
input <- load_inputs(cache)
check_excluded <- function(comparison) {
  excluded <- comparison$excluded
  if (!nrow(excluded)) return(list(rows = 0L))
  residual_ratio <- numeric(nrow(excluded))
  groups <- split(seq_len(nrow(excluded)), paste(excluded$conditioning_snps))
  for (group in groups) {
    conditioning <- excluded$conditioning_snps[[group[[1L]]]]
    design <- input$design
    if (!is.na(conditioning) && nzchar(conditioning)) {
      variants <- strsplit(conditioning, ";", fixed = TRUE)[[1L]]
      design <- bigQTL::add_snps_to_covariates(input$bigsnp, variants, design)
    }
    basis <- qr(cbind(1, as.matrix(design)))
    columns <- match(excluded$snp[group], input$bigsnp$map$marker.ID)
    dosages <- input$bigsnp$genotypes[, columns, drop = FALSE]
    original_norm <- sqrt(colSums(sweep(dosages, 2L, colMeans(dosages))^2))
    residual_norm <- sqrt(colSums(qr.resid(basis, dosages)^2))
    residual_ratio[group] <- residual_norm / pmax(original_norm, 1)
  }
  list(rows = nrow(excluded), residual_norm_ratio_max = max(residual_ratio),
       numerical_rank_deficient_rows = sum(residual_ratio <= 1e-10))
}
stepwise$excluded_design_check <- check_excluded(stepwise)
allbutone$excluded_design_check <- check_excluded(allbutone)
direct_fit <- function() {
  records <- list()
  for (phenotype in features) {
    expected <- selection$screened[[phenotype]]$selected
    for (stage in c("stepwise", "allbutone")) {
      table <- if (stage == "stepwise") stepwise$native else allbutone$native
      table <- table[table$pheno == phenotype, ]
      index <- if (stage == "stepwise") "step" else "indep"
      for (i in seq_len(nrow(expected))) {
        variant <- expected$variant[[i]]
        index_value <- if (stage == "stepwise") i - 1L else i
        candidates <- table[table[[index]] == index_value, ]
        row <- candidates[candidates$snp == variant, ]
        stopifnot(nrow(row) == 1L)
        if (stage == "stepwise") {
          lead <- candidates$snp[[which.min(candidates$pvalue)]]
          stopifnot(identical(lead, variant))
        }
        conditioning <- if (is.na(row$conditioning_snps) || !nzchar(row$conditioning_snps)) {
          character()
        } else {
          strsplit(row$conditioning_snps, ";", fixed = TRUE)[[1L]]
        }
        model_data <- bigQTL::add_snps_to_covariates(
          input$bigsnp, c(conditioning, variant), input$design
        )
        names(model_data)[[ncol(model_data)]] <- "target_snp"
        model_data$phenotype <- bigQTL:::rint(input$expression[, phenotype])
        fit <- stats::coef(summary(stats::lm(phenotype ~ ., model_data)))["target_snp", ]
        direct <- setNames(as.numeric(fit), fit_stats)
        differences <- unlist(row[fit_stats], use.names = TRUE) - direct
        records[[length(records) + 1L]] <- data.frame(
          pheno = phenotype, stage = stage, index = index_value, variant = variant,
          conditioning_snps = row$conditioning_snps, beta = row$beta, se = row$se,
          t_stat = row$t_stat, pvalue = row$pvalue,
          beta_abs_diff = abs(differences[["beta"]]), se_abs_diff = abs(differences[["se"]]),
          t_abs_diff = abs(differences[["t_stat"]]), p_abs_diff = abs(differences[["pvalue"]]),
          p_log10_abs_diff = abs(log10(row$pvalue) - log10(direct[["pvalue"]]))
        )
      }
    }
  }
  do.call(rbind, records)
}
models <- direct_fit()
summarize_stage <- function(comparison) comparison[c("counts", "stats", "excluded_design_check")]
timed <- runs[!startsWith(names(runs), "rep-0-")]
median_time <- function(engine) {
  values <- Filter(function(run) run$engine == engine, timed)
  stats::median(vapply(values, function(run) run$elapsed, numeric(1L)))
}
legacy_median <- median_time("legacy")
native_median <- median_time("fastqtl")
commands <- function(cmd, args) tryCatch(system2(cmd, args, stdout = TRUE),
                                         error = function(error) conditionMessage(error))
jsonlite::write_json(
  list(legacy = library_identity(baseline), native = library_identity(native),
       git_head = commands("git", c("rev-parse", "HEAD")),
       modified_source_sha256 = commands("sha256sum", c("R/bigQTL.R", "R/fastqtl.R",
                                                         "src/scan.cpp", "src/arrow_output.h")),
       r_version = R.version.string, platform = R.version$platform,
       cpu_model = sub("^model name[[:space:]]*:[[:space:]]*", "",
                       grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)[[1L]]),
       cpu_quota = readLines("/sys/fs/cgroup/cpu.max", warn = FALSE),
       thread_settings = as.list(Sys.getenv(c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                                             "ARROW_NUM_THREADS"))),
       order_seed = 20261204L, timings = runs, legacy_median_seconds = legacy_median,
       native_median_seconds = native_median, speedup = legacy_median / native_median,
       parity = list(stepwise = summarize_stage(stepwise),
                     allbutone = summarize_stage(allbutone)),
       direct_lm = models),
  file.path(output, "results.json"), auto_unbox = TRUE, digits = 17, pretty = TRUE
)
