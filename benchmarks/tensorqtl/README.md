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
