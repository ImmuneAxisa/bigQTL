# Shared runner for the interactive torch fidelity vignettes.
fidelity_session <- function(repo, prepared, source, python = "python3",
                             device = "cuda:0", reference_device = "auto",
                             output = tempdir(), profile_rss = FALSE) {
  path <- function(x) normalizePath(x, mustWork = TRUE)
  repo <- path(repo)
  prepared <- path(prepared)
  source <- path(source)
  if (!file.exists(file.path(prepared, "inputs.json"))) stop("Use a prepared GEUVADIS panel")
  python <- unname(Sys.which(path.expand(python)))
  if (!nzchar(python)) stop("Set python to the reference environment executable")
  if (!grepl("^(cpu|mps|cuda(:[0-9]+)?)$", device)) stop("Use cpu, cuda, cuda:N or mps")
  if (identical(reference_device, "auto"))
    reference_device <- if (startsWith(device, "cuda")) "cuda" else "cpu"
  reference_device <- match.arg(reference_device, c("cpu", "cuda"))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  run <- tempfile("tensorqtl-fidelity-", tmpdir = path(output))
  if (!dir.create(run)) stop("Cannot create benchmark output folder")
  config <- list(repo = repo, prepared = prepared, source = source, python = python,
                 device = device, reference_device = reference_device, output = run,
                 profile_rss = isTRUE(profile_rss))
  revision <- function(args) {
    if (!nzchar(Sys.which("git"))) return(NULL)
    x <- suppressWarnings(system2("git", shQuote(c("-C", repo, args)),
                                 stdout = TRUE, stderr = TRUE))
    if (is.null(attr(x, "status"))) x else NULL
  }
  jsonlite::write_json(c(config, list(
    revision = revision(c("rev-parse", "HEAD")),
    tracked_changes = revision(c("status", "--short", "--untracked-files=no")),
    visible_cuda_devices = Sys.getenv("CUDA_VISIBLE_DEVICES", unset = NA_character_),
    platform = as.list(Sys.info()[c("sysname", "release", "machine")])
  )), file.path(run, "run.json"), auto_unbox = TRUE, pretty = TRUE)
  config
}

fidelity_run <- function(config, mode, permutations = 128L) {
  mode <- match.arg(mode, c("nominal", "interaction", "discovery"))
  scripts <- file.path(config$repo, "benchmarks", "tensorqtl")
  stage <- file.path(config$output, mode)
  if (!dir.create(stage)) stop("This mode already ran. Start a new fidelity_session().")
  execute <- function(label, command, args, env = character()) {
    log <- file.path(stage, paste0(label, ".log"))
    if (config$profile_rss && identical(unname(Sys.info()["sysname"]), "Linux")) {
      args <- c(file.path(config$repo, "benchmarks", "profile_rss.py"), command, args)
      command <- config$python
    }
    settings <- c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1", "MKL_NUM_THREADS=1",
                  "VECLIB_MAXIMUM_THREADS=1", env)
    status <- system2(command, shQuote(args), stdout = log, stderr = log, env = settings)
    status
  }
  reference <- file.path(stage, "reference")
  generator <- switch(mode, nominal = "generate_reference.py",
                      interaction = "generate_interaction_reference.py",
                      discovery = "generate_discovery_reference.py")
  options <- c("--source", config$source, "--device", config$reference_device,
               "--prepared-dir", config$prepared, "--output", reference)
  rscript <- file.path(R.home("bin"), "Rscript")
  if (mode != "interaction") options <- c(options, "--permutations", as.character(permutations))
  if (mode == "discovery") options <- c(options, "--rscript", rscript)
  visibility <- if (config$reference_device == "cpu") "CUDA_VISIBLE_DEVICES=" else character()
  if (execute("stock", config$python, c(file.path(scripts, generator), options), visibility) != 0L)
    stop("Stock tensorQTL run failed. See ", file.path(stage, "stock.log"))
  oracle <- if (mode == "nominal") file.path(reference, "nominal.tsv") else reference
  report <- file.path(stage, "comparison.json")
  status <- execute("bigqtl", rscript, c(file.path(scripts, paste0("compare_", mode, ".R")),
                                       config$prepared, oracle, report, config$device))
  if (!file.exists(report)) stop("Comparison stopped before producing a report. See ", file.path(stage, "bigqtl.log"))
  list(status = status, directory = stage, reference = reference,
       oracle = jsonlite::read_json(file.path(reference, "manifest.json"), simplifyVector = TRUE),
       comparison = jsonlite::read_json(report, simplifyVector = TRUE))
}

fidelity_inputs <- function(config) {
  path <- config$prepared
  read <- function(name) utils::read.delim(file.path(path, paste0(name, ".tsv")), check.names = FALSE)
  ids <- read("samples")$sample_name
  map <- read("variants")
  coords <- read("coordinates")
  expression <- read("expression")
  covariates <- read("covariates")
  stopifnot(identical(ids, expression$sample_name), identical(ids, covariates$sample_name),
            .Platform$endian == "little")
  backing <- tempfile("genotype-", tmpdir = config$output)
  if (!file.symlink(file.path(path, "dosages.f32"), paste0(backing, ".bk")))
    stop("Cannot link read-only dosages")
  geno <- bigstatsr::FBM(length(ids), nrow(map), type = "float", backingfile = backing,
                        create_bk = FALSE, is_read_only = TRUE)
  sample_matrix <- function(x) {
    ans <- as.matrix(x[-1L])
    rownames(ans) <- ids
    ans
  }
  prep <- jsonlite::read_json(file.path(path, "inputs.json"))
  list(bigpheno = bigQTL::bigPheno(sample_matrix(expression)),
       bigsnp = list(genotypes = geno, fam = data.frame(sample.ID = ids), map = map),
       pheno_coord = coords, design_base = sample_matrix(covariates), cis_window = prep$cis_window,
       engine = "torch", do_rint = FALSE, min_snps = 1L, output_dir = NULL)
}
