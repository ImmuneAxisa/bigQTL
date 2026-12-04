# GEUVADIS cis benchmark

For end-to-end software installation, pinned downloads, input formatting,
matched model settings, output interpretation and historical source builds,
start with [the validation vignette](../vignettes/qtl-validation.Rmd).
On Linux x86-64 with R >=4.2 and the listed OS prerequisites:

```sh
bash benchmarks/reproduce_validation.sh --work-dir "$HOME/bigqtl-validation" --profile smoke
```

The shell entry point installs R packages locally, verifies pinned FastQTL,
bgzip/tabix and PLINK 2 executables, downloads/checks/formats GEUVADIS, then
runs the comparisons. `smoke` uses 32 permutations and one timed repeat;
`standard` uses 1,000 permutations and the recorded repeat counts; `full`
also runs all 301 features and multi-signal conditioning; `historical` builds
the archived implementations used in the vignette's timing tables in isolated
libraries. `--dry-run` lists commands without running them; `--prepare-only` stops after formatting. `--skip-install` uses the
current R environment and installed bigQTL; `--data-dir` can reuse an
existing cache. Each invocation writes a new timestamped results directory
with `workflow.json`, numbered logs, software identities and full reports.
It does not replace the vignette's recorded CSV snapshots. R dependencies
are resolved from CRAN and recorded, rather than locked to old versions.
[Historical workflow smoke-test record](reproduction-smoke.json) covers the earlier Python runner with a fresh Python
environment, fresh bigQTL install, fresh data downloads, all 61,550 pairs,
32 permutations, and additional conditional/archived-output checks. These
checks do not replace the recorded 1,000-permutation timing benchmarks. The
shell/R port did not rerun or overwrite those measurements. Its R preparation
and dosage checker were verified byte for byte against the existing inputs.

Preparation, orchestration, downloads and checks are R. The only retained
Python files are `run_arrow_output.py` and `profile_rss.py`, which execute
fresh benchmark processes and sample RSS (standard library only, Python >=3.9).
The standard/full profiles do not require Python. The vignette reads folded
core model examples from the same packaged R source used by the harnesses.

The harness compares bigQTL backends using the public GEUVADIS inputs from the [tensorQTL example](https://github.com/broadinstitute/tensorqtl/tree/0c4db65a0cdc47f3b824ae530b89d270ef5e0096/example). The default slice contains 445 samples, the first eight chr18 phenotypes in BED order, 26 covariates, and all polymorphic variants within any of their inclusive ±1 Mb windows. Preparation aligns all sample columns to the PSAM order and uses the same float32 ALT dosages for the FBM and optional reference VCF. Input assets are checked against pinned SHA-256 hashes.

Install the checkout as an R package along with the benchmark's `jsonlite` and `digest` dependencies. Prepare the inputs with native R package `pgenlibr==0.7.1`; `install_validation_deps.R` pins its source SHA-256. For the CLI comparison, put `bgzip` and `tabix` on PATH and use the Linux binary from the pinned [FastQTL fork](https://github.com/francois-a/fastqtl/tree/3af620bac046b6e4ec06e26c95c7135e6d415c80). That snapshot ships `bin/fastQTL.static` with SHA-256 `d09fa0746561d6371c95ca44f12f34e014f849f38a9c636e8edcf8920e635ae7`. The shipped binary's compiler and build flags are unverified.

```sh
R CMD INSTALL .
Rscript benchmarks/prepare_geuvadis.R /tmp/bigqtl-geuvadis --reference
export FASTQTL_BIN=/path/to/fastqtl/bin/fastQTL.static
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript benchmarks/run_geuvadis.R /tmp/bigqtl-geuvadis/genes-8-window-1000000
```

Omit `--reference` and unset `FASTQTL_BIN` to compare the bigQTL backends alone. The R script defaults to one worker, five timed repeats after one warm-up, and 1,000 fixed-count permutations per phenotype. Set `BIGQTL_BENCH_THREADS`, `BIGQTL_BENCH_REPEATS`, or `BIGQTL_BENCH_PERMUTATIONS` to override those settings. CLI execution stays single-threaded. Use `--genes` and `--window` at preparation time to vary the workload. Use `--genes 301` and `BIGQTL_BENCH_NOMINAL_ONLY=1` to time nominal mapping on all chr18 phenotypes without running permutations.

Set `BIGQTL_BENCH_METHODS` to a comma-separated list of method names for a focused run. Include `native_nominal_memory` alongside other nominal methods to run the nominal parity gate. Include a native permutation method and `fastqtl_permutation_cli` to compare permutation leads with FastQTL. On little-endian hosts, `BIGQTL_BENCH_MAP_DOSAGES=1` maps the prepared float32 dosages read-only to avoid writing a separate genotype FBM.

Each run leaves a new `run-*` directory under the prepared slice (or the new directory specified by `BIGQTL_BENCH_OUTPUT`) with the input and run manifest, per-repeat timings, comparison tables, and first timed run outputs. The in-memory current scan invokes its existing cis selection and association helpers. The current Parquet method invokes `marginalQTL()` with no RINT and `min_snps = 1`. Its output includes the legacy result structure. The unbatched native method dispatches one phenotype per native call. Timed runs start with a constructed FBM for each R method and include CLI input parsing for each CLI run. Format and index preparation and FBM setup are timed separately. The CLI writes TSV and logs, and the native and current R methods report Parquet output sizes including any metadata files. Per-repeat timings include process CPU seconds and Linux process I/O accounting where available. Linux read counters generally omit reads served from the page cache.

To profile a single method in a fresh Linux process, select a method name from the timing table and run it through the RSS sampler. The measurement includes process startup, FBM setup, scan, and output. RSS is summed across live processes every 10 ms, so shared pages can be counted more than once and peaks between samples can be missed.

```sh
BIGQTL_BENCH_PROFILE_METHOD=native_permutation_memory \
  python3 benchmarks/profile_rss.py Rscript benchmarks/run_geuvadis.R \
  /tmp/bigqtl-geuvadis/genes-8-window-1000000
```

The parity checks require the same nominal phenotype–variant pairs, aligned effects and standard errors within absolute plus relative tolerance, and agreement in log-scale nominal p-values. Permutation comparisons also require the same lead and cis count per phenotype. The two backends draw independent permutation sequences even when given the same seed. The harness reports empirical and beta-adjusted p-value differences without treating them as shared-permutation comparisons.

## Arrow output comparison

Install the old and new native implementations into separate R libraries. Use
the prepared 301-phenotype panel for nominal timing and the eight-phenotype panel
for permutation parity. Each run uses a fresh R process with one analysis worker,
one BLAS thread, and read-only mapped float32 dosages. The nominal comparison
runs one warmup and three timed repeats in randomized order and includes the
legacy `marginalQTL()` disk path. Elapsed time covers the scan and output. Sampled
peak RSS covers the process and descendants, including setup.

```sh
python3 benchmarks/run_arrow_output.py /tmp/bigqtl-geuvadis/genes-301-window-1000000 \
  --old-library /path/to/old-lib --new-library /path/to/arrow-lib \
  --rscript /path/to/Rscript --work-dir /tmp/bigqtl-arrow-nominal \
  --report /tmp/arrow-output-nominal.json
python3 benchmarks/run_arrow_output.py /tmp/bigqtl-geuvadis/genes-8-window-1000000 \
  --old-library /path/to/old-lib --new-library /path/to/arrow-lib \
  --rscript /path/to/Rscript --work-dir /tmp/bigqtl-arrow-permutation \
  --report /tmp/arrow-output-permutation.json --permutations 1000 --repeats 1
```

The comparison aligns SNP rows by phenotype, SNP, and step. It checks exact
native-to-native statistics and lead tables and uses numerical tolerances for
the legacy comparison. The permutation run uses the same fixed-count procedure
and seed for both native implementations.
[Nominal run record](arrow-output-nominal.json) · [Permutation run record](arrow-output-permutation.json)

[Recorded benchmark results](results.md)

## FastQTL and PLINK validation vignette

`vignettes/qtl-validation.Rmd` renders packaged summary/plot data offline.
The full comparison records and pair CSVs remain here, outside the installed
package. See [PLINK design and commands](plink-geuvadis.md), including the exact
PLINK 2 release with `--glm mperm` support. A current nominal FastQTL comparison
can be refreshed independently of the long timing runs:

```sh
Rscript benchmarks/compare_fastqtl_current.R \
  /path/to/genes-8-window-1000000 /path/to/fastQTL.static /path/to/new/output
```

This validates statistical agreement and makes no new timing claim. Historical
FastQTL timing records retain their original source builds and output scopes.
Build/install the source tarball to make `vignette("qtl-validation", package =
"bigQTL")` available.
