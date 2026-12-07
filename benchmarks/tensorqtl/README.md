# tensorQTL CPU reference oracle

The small checked-in fixture executes the unmodified tensorQTL v1.0.10 sources
at commit `7891947d45f58ac941211538ae7d6e63caa9a9cb`. The annotated tag object is
`85fbf69c24f80c5fb77f65265d067aa3c84e9e52`. The manifest records source file
hashes, library versions, input conventions, tolerances and output SHA-256 hashes.

Install R with the qvalue package, then create an isolated Python environment and install the pinned runtime. The CPU
PyTorch wheel keeps the reference usable on a machine without an accelerator.

```sh
python3 -m venv /tmp/tensorqtl-reference-env
/tmp/tensorqtl-reference-env/bin/pip install numpy==1.26.4 scipy==1.14.1 pandas==2.2.3 pandas-plink==2.3.2
/tmp/tensorqtl-reference-env/bin/pip install torch==2.5.1 --index-url https://download.pytorch.org/whl/cpu
git clone --branch v1.0.10 --depth 1 https://github.com/broadinstitute/tensorqtl.git /tmp/tensorqtl-reference-source
/tmp/tensorqtl-reference-env/bin/python benchmarks/tensorqtl/generate_reference.py \
  --source /tmp/tensorqtl-reference-source --rscript /path/to/Rscript \
  --output /tmp/tensorqtl-replay
diff -qr tests/testthat/fixtures/tensorqtl-v1.0.10 /tmp/tensorqtl-replay
```

The output directory must be empty. With the recorded environment, all generated
fixture files should agree byte for byte. Across CPU libraries, assess numeric
columns using the recorded tolerance policy and inspect discrete decisions.
Source changes or a different commit cause regeneration to fail before execution.

The synthetic panel has 64 samples, two covariates, eight variants and two
phenotypes. The first column of every input matrix is its row identifier.
`genotype.tsv` is variants by samples and preserves missing values as upstream's
`-9` sentinel. `imputed_genotype.tsv` contains the exact float32-imputed values.
`phenotype.tsv` is phenotypes by samples. `covariates.tsv` is samples by covariates.
`fixed_permutations.tsv` has one row per sample and one column per permutation,
with **one-based** entries for R. Python consumes its transpose minus one.

`nominal.tsv` has the observed correlation, slope, standard error, t statistic,
two-sided p-value, residual variances and degrees of freedom for every pair.
`nominal_double.tsv` uses the same float32-rounded inputs converted to double.
`nominal_no_covariates.tsv` checks the intercept-only case. A constant genotype
row yields missing nominal statistics. `alleles.tsv` preserves the release's
carrier boundaries and integer truncation in minor allele counts.
`permutation_maxima.tsv` records every window-wide null maximum.
`permutation_summary.tsv` records the lead, empirical count, effective degrees
of freedom, fitted beta shapes and adjusted p-values.

The independent-signal fixture uses separate `independent_genotype.tsv` and
`independent_phenotype.tsv` inputs with the same sample and covariate alignment.
Both genes use chr1, start=end=130, window=1000. Variant positions are 100, 110,
..., 170 in input order. A noisy proxy `variant_3` is the marginal gene_1 lead.
The forward pass adds `variant_1`; its backward scan replaces the proxy with
`variant_2`. `independent_input.tsv` records the full discovery scan table passed
to the actual upstream `map_independent` function. For this two-gene controller
fixture, q-values are explicitly supplied as 0.01 for both genes. The inherited
cutoff is the maximum of their real discovery beta p-values.
`independent_trace.tsv` records actual conditional scans, conditioning IDs,
cutoff and decisions. `independent.tsv` records the final upstream output.
A separate 200-gene synthetic p-value calibration fixture contains 40 geometric
small p-values and 160 evenly spaced null p-values, in shuffled order.
`qvalue_input.tsv`, `qvalues.tsv` and `qvalue_summary.tsv` capture actual
`qvalue::qvalue(p)` with its default settings, the same invocation used by
upstream rfunc.qvalue. The summary records package version, pi0, lambda, passing
count and the maximum passing p-value used for independent mapping. These
synthetic p-values validate the discovery calculation separately from the
regression fixture. GEUVADIS cohort-wide discovery validation uses the declared
complete family in the calibration milestone.

To regenerate GEUVADIS nominal and permutation references, reuse the existing
checksum-pinned R preparation. Both tools use float32 ALT dosages in PSAM order.

```sh
Rscript benchmarks/prepare_geuvadis.R /tmp/bigqtl-geuvadis
/tmp/tensorqtl-reference-env/bin/python benchmarks/tensorqtl/generate_reference.py \
  --source /tmp/tensorqtl-reference-source \
  --prepared-dir /tmp/bigqtl-geuvadis/genes-8-window-1000000 \
  --permutations 32 --output /tmp/tensorqtl-geuvadis-reference
```

The GEUVADIS reference writes complete nominal rows, permutation maxima and a
lead summary. These generated workload outputs belong in the run directory.
They include prepared-input hashes in the manifest. Choose `--genes 301` in the
R preparation for the complete chr18 panel. The runtime parity tests consume
the small saved TSVs and require no Python installation.

## Whole-chromosome discovery and independent signals

Prepare all 301 chr18 phenotypes and use the same fixed permutation orders for
the pinned Python release and the public R workflow. These commands assume
the Python reference environment described above is active and R has qvalue,
torch and the CPU runtime installed.

```sh
Rscript benchmarks/prepare_geuvadis.R /tmp/bigqtl-geuvadis --genes 301
python benchmarks/tensorqtl/generate_discovery_reference.py \
  --source /tmp/tensorqtl-reference-source \
  --prepared-dir /tmp/bigqtl-geuvadis/genes-301-window-1000000 \
  --permutations 128 --output /tmp/reference-301
Rscript benchmarks/tensorqtl/compare_discovery.R \
  /tmp/bigqtl-geuvadis/genes-301-window-1000000 /tmp/reference-301 /tmp/comparison-301.json
```

The recorded CPU comparison is in `geuvadis-discovery-comparison-128.json`.
Both implementations selected the same 212 genes and all 367 gene/rank/variant
tuples. These results use 128 permutations per phenotype.

The [interactive-workflow CPU smoke report](geuvadis-discovery-fidelity-smoke.json)
uses the same 301 phenotypes with a 100 kb window and 32 permutations. It
matched 221 discoveries and all 422 independent calls. To repeat that
profile, add `--window 100000` to preparation, use the resulting
`genes-301-window-100000` directory, and set `--permutations 32`.


## Permutation memory scaling

From the repository root, run each workload in a separate process. On Linux
the included sampler measures resident memory for the process and descendants.
The fixture has 256 samples and four phenotypes sharing a cis window. It holds
the scratch budget at 4 MiB while varying either SNPs or permutations. All
three runs selected caps of 64 variants and 120 permutations per tile with
zero allocation retries. The
script checks that every phenotype tested every SNP and has a finite empirical
p-value.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python benchmarks/profile_rss.py Rscript benchmarks/tensorqtl/memory_scaling.R cpu 256 32
python benchmarks/profile_rss.py Rscript benchmarks/tensorqtl/memory_scaling.R cpu 2048 32
python benchmarks/profile_rss.py Rscript benchmarks/tensorqtl/memory_scaling.R cpu 256 256
```

| Variants | Permutations | Sampled peak CPU RSS (MiB) |
| ---: | ---: | ---: |
| 256 | 32 | 595 |
| 2048 | 32 | 642 |
| 256 | 256 | 603 |

Measured with R 4.5.3 and R torch 0.17 on Linux. RSS includes R, libtorch,
FBM pages and output objects. The scratch budget controls tile dimensions.
These measurements cover the fixture sizes above. Device memory requires a
device-specific profiler.

## Joint cis interaction scans

The eight-gene GEUVADIS comparison uses 445 samples and their prepared
covariates. It fits PC1, a binary indicator for PC1 above its median, and PC1
and PC2 jointly. Each fit removes the original exposure PCs from the covariate
matrix. The Python generator calls the pinned release's mean imputation,
interaction MAF filter and joint regression routines. It applies the release's
cis windows, stable rank-half split and maximum absolute interaction t rule.
The GEUVADIS data and generated per-term tables stay in the run directory.

```sh
prepared=/tmp/bigqtl-geuvadis/genes-8-window-1000000
reference=/tmp/geuvadis-interaction-reference
/tmp/tensorqtl-reference-env/bin/python benchmarks/tensorqtl/generate_interaction_reference.py \
  --source /tmp/tensorqtl-reference-source --prepared-dir "$prepared" --output "$reference"
Rscript benchmarks/tensorqtl/compare_interaction.R "$prepared" "$reference" /tmp/interaction-cpu.json cpu
```

On an enabled CUDA or Apple Metal host, reuse the same prepared data and
reference, and run the matching command. Each report requires a fresh path.

```sh
Rscript benchmarks/tensorqtl/compare_interaction.R "$prepared" "$reference" /tmp/interaction-cuda.json cuda
Rscript benchmarks/tensorqtl/compare_interaction.R "$prepared" "$reference" /tmp/interaction-mps.json mps
```

The comparison verifies file hashes and calls `marginalQTL()` with the torch
interaction backend. It matches every phenotype, variant, model term and
exposure by name, checks df and lead SNPs, and compares signed beta, SE, t and
two-sided p-values on the negative log10 scale. The report counts strict
fixture tolerance excursions and identifies the worst normalized error for
each statistic. The script returns a nonzero exit status for a failed panel.

The lead check reports exact SNP matches separately. It accepts a different
lead only when the two SNPs have identical input dosages and their scores
are within tolerance in both implementations. This covers the GEUVADIS
binary-exposure tie where the release gives the pair scores one float32 step
apart. The scan chooses the first variant in input order on an exact tie.

The recorded [CPU comparison](geuvadis-interaction-comparison.json) covers
520,765 keyed terms and all 24 phenotype-by-panel leads. All term statistics
met the fixture tolerances. There were 23 exact lead matches and one
dosage-equivalent lead. The three scans took 45 seconds in total with a
sampled process peak of 837 MiB, including reference comparison and
in-memory output.

## Accelerator smoke tests

Run the public nominal, permutation, independent and interaction smoke
tests on a machine with a CUDA- or MPS-enabled R torch installation.

```sh
Rscript -e 'testthat::test_local(".", filter = "torch-(device|hardware|interaction|retry)")'
```

Check the skip summary for the requested device. For the GEUVADIS interaction
run above, the report includes wall time, effective tile width, retry count
and host operations. Capture process RSS and device memory separately using the
target platform's profiler. CUDA and Apple MPS execution and the 64 GB target
remain pending real-hardware verification.

## Interactive GPU fidelity

The [nominal and interaction vignette](../../vignettes/torch-cis-fidelity.Rmd)
runs the eight-phenotype panel. The
[discovery and independent signals vignette](../../vignettes/torch-discovery-fidelity.Rmd)
uses the 301-phenotype discovery family and shows how to reuse discovery or
apply gene-specific cutoffs. Open an Rmd and run the chunks in order, or call
`rmarkdown::render()` with `params = list(run_benchmarks = TRUE, ...)`.
Use absolute paths for the checkout, input panel, stock source and report
directory when rendering. Each live run creates a fresh report directory.

All stock generators accept `--device cpu` or `--device cuda`. The R
comparators accept a fourth positional argument selecting `cpu`, `cuda:N`
or `mps`. For matched NVIDIA devices, expose one GPU to both runtimes with
`CUDA_VISIBLE_DEVICES` and use R's `cuda:0`. For Apple Silicon, compare R
`mps` with the stock CPU reference. Benchmarks report the actual devices.
The benchmark defaults maintain the pinned v1.0.10 method. Grouped phenotypes,
trans mapping, tensorQTL file formats and interaction-specific independent
discovery are outside the port's current scope.
