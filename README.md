# bigQTL

bigQTL is an R package for scalable conditional cis-QTL analysis that is built to work with file-backed matrices (FBM) from the bigstatsr / bigsnpr ecosystem. It provides fast within-gene and across-gene workflows for stepwise conditional QTL mapping, all-but-one conditioning, and eigenMT multiple-testing correction — all while keeping large genotype and phenotype matrices on disk.

Key goals:
- Scale cis-QTL discovery to large sample sizes using disk-backed FBMs
- Provide reproducible, partitioned Parquet outputs for downstream analysis
- Offer eigenMT-based multiple-testing correction with a Ledoit–Wolf shrinkage estimator

Repository: https://github.com/ImmuneAxisa/bigQTL

Table of contents
- Features
- System requirements
- Installation
- Quickstart examples
- Output format
- Conventions & best practices
- Vignettes & validation
- Development & contributing
- License & citation
- Contact

Features
- Conditional QTL analysis
  - bigQTL(): all-in-one wrapper with automatic PC computation
  - run_conditional_qtl(): stepwise conditioning and all-but-one conditioning
  - process_pheno(), run_stepwise(), run_allbutone()
- eigenMT multiple-testing correction
  - lw_shrink_geno(), count_eigenvalues(), eigenMT_gene(), eigenMT_batch()
- Data-preparation utilities
  - compute_geno_pcs(), compute_pheno_pcs(), rint()
- Helper utilities
  - get_pheno_indices(), get_snp_indices(), get_cis_snps(), add_snps_to_covariates()
- bigPheno S3 class for wrapping phenotype/expression matrices in an FBM
- Output written as partitioned Apache Parquet datasets (via arrow)
- Parallelism controls:
  - `ncores` — parallelism within-phenotype (SNP-level)
  - `ncores_phenos` — parallelism across phenotypes

System requirements
- R >= 4.1
- Suggested system libraries for package installation:
  - libhdf5-dev
  - libcurl4-openssl-dev

R package dependencies (declared in DESCRIPTION)
- bigstatsr
- bigsnpr
- arrow
(Development / vignette only)
- reticulate, knitr, rmarkdown

# Installation

Install system libraries (example for Debian/Ubuntu):
```bash
sudo apt-get update
sudo apt-get install -y libhdf5-dev libcurl4-openssl-dev
```

Install R dependencies:
```r
install.packages(c("bigstatsr", "bigsnpr", "arrow"))
# For vignette / validation:
install.packages(c("reticulate", "knitr", "rmarkdown"))
```

Install bigQTL from GitHub:
```r
# one of:
# with remotes
remotes::install_github("ImmuneAxisa/bigQTL")

# or clone and install locally
git clone https://github.com/ImmuneAxisa/bigQTL.git
cd bigQTL
R CMD build .
R CMD INSTALL bigQTL_*.tar.gz
```

Python environment for eigenMT validation (optional)
The repository includes an eigenMT validation vignette that compares the R implementation to the original Python version. To create the conda environment used in the vignette:
```r
library(reticulate)
reticulate::conda_create(
  "eigenMT",
  packages = c("numpy", "scipy", "scikit-learn", "pandas"),
  python_version = "3.8"
)
```

# Quickstart

Below are short examples demonstrating common workflows. These assume you have:
- A bigSNP object (from bigsnpr) or genotype FBM
- A bigPheno object or expression FBM
- A design matrix with sample IDs that match the genotype and phenotype objects

1) Construct a bigPheno object (example)
```r
library(bigQTL)
# Suppose expr_mat is a matrix with rows = samples, cols = phenotypes
bp <- bigPheno(expr_mat, rowData = my_rowdata)
```

2) Compute genotype PCs (recommended)
```r
pcs <- compute_geno_pcs(bigsnp, n_pcs = 10, ncores = 4)
```

3) Run all-in-one QTL analysis (PC computation is explicitly requested)
```r
res <- bigQTL(
  bigpheno    = bp,
  bigsnp      = bigsnp,
  pheno_coord = pheno_coord_df,  # data.frame with pheno_name, chromosome, start, end
  design_base = design_matrix,   # rownames must be sample IDs
  n_pheno_pcs = 5,
  n_geno_pcs  = 5,
  output_dir  = "output/"
)
```

4) Run stepwise conditional cis-QTL analysis directly
```r
res <- run_conditional_qtl(
  bigpheno    = bp,
  bigsnp      = bigsnp,
  pheno_coord = pheno_coord_df,
  design_base = design_matrix,
  output_dir  = "output/",
  ncores      = 4,
  ncores_phenos = 8
)
# Writes Parquet datasets under output_dir/fastqtl/stepwise and output_dir/fastqtl/allbutone
```

5) Apply eigenMT correction per phenotype or in batch
```r
# Run eigenMT over a batch of phenotypes
eigenMT_batch(bigsnp, pheno_coord = pheno_coord_df, ind.row = ind_row, ncores = 4)
```

# Native FastQTL-compatible scans

The public wrappers use the native engine by default. Supply covariates in a
matrix or data frame with sample IDs as row names. `bigQTL()` adds five
phenotype PCs and five genotype PCs by default. The wrappers apply a rank-based
inverse normal transformation to phenotypes by default. Call `fastqtl_cis()`
directly for a scan with caller-supplied covariates and untransformed phenotypes.

Supply finite phenotype values and genotype dosages. For a standard
hard-call `FBM.code256`, fast-impute missing genotypes before the scan
using per-variant means rounded to two decimal places.

```r
bigsnp$genotypes <- bigsnpr::snp_fastImputeSimple(
  bigsnp$genotypes, method = "mean2", ncores = 4
)
```

For other genotype encodings, supply pre-imputed dosages.

```r
fit <- fastqtl_cis(
  bigpheno = bp, bigsnp = bigsnp, pheno_coord = pheno_coord,
  design = design_matrix,
  mode = "permutation", n_perm = 1000, seed = 42,
  threads = 4, output_dir = "results/native"
)
fit$lead  # nominal, empirical and beta-adjusted p-values, Storey q-values
fit$nominal  # per-variant results, including permutation p-values

# Test exactly the caller's custom inclusive intervals.
nominal <- fastqtl_cis(
  bp, bigsnp, custom_intervals, design = design_matrix,
  cis_window = 0, mode = "nominal", output_dir = "results/nominal",
  output_rows = 250000L
)
```

For a nominal cis scan on CPU, install R torch and its CPU runtime, then select
`engine = "torch"` on `marginalQTL()`. Set the phenotype transformation and
minimum window size explicitly when comparing with Python tensorQTL.

```r
fit <- marginalQTL(
  bigpheno, bigsnp, pheno_coord, design_base,
  engine = "torch", do_rint = FALSE, min_snps = 1L,
  output_dir = NULL, torch_args = list(block_variants = 128L)
)
fit$marginal  # signed effect, SE, t statistic and two-sided p per pair
fit$lead      # best tested variant and status per phenotype
```

With an output directory, the torch engine writes partitioned Parquet datasets
using these names.

| Result | Folder | Rows |
| --- | --- | --- |
| `fit$marginal` | `torch/marginal` | Unconditioned associations at step zero |
| `fit$stepwise` | `torch/stepwise` | Forward scans with at least one conditioned SNP |
| `fit$allbutone` | `torch/allbutone` | Backward scans, with `indep` identifying the omitted forward rank |
| `fit$interaction` | `torch/interaction` | Genotype, exposure, and genotype-by-exposure terms |

Each per-variant table carries its name in `analysis`. On disk, its corresponding
`*_dir` points to a readable dataset, including when a requested table is empty.
Independent mode also writes `torch/independent.parquet` and
`torch/trace.parquet`. All torch modes write `torch/lead.parquet`.
Replace earlier torch reads of `fit$stepwise` for step-zero or interaction rows
with `fit$marginal` or `fit$interaction`, respectively.

The per-variant `fit_status` field is an integer. A nonzero code retains
the SNP row with missing statistics and excludes that fit from selection
and permutation maxima. Existing window and allele filters apply before
the scan.

| Code | Meaning |
| --- | --- |
| 0 | Estimable fit |
| 1 | SNP has no residual variation after adjustment |
| 2 | Phenotype has no residual variation after adjustment |
| 3 | Joint interaction design is rank deficient |
| 4 | SNP is already included as a conditioning covariate |
| 5 | Numerical failure |

`fit$metadata` records precision, sample order and residual degrees of freedom.
`bigQTL()` applies its usual PC preprocessing. Set both PC counts to zero
for a prepared covariate matrix and use `do_conditioning = FALSE` for nominal mapping.

For independent cis signals the torch engine runs a permutation scan, computes
Storey q-values across the discovery family, and keeps the largest beta p-value
among FDR-passing phenotypes as the shared conditional cutoff. Install the
Bioconductor package `qvalue` for discovery. The default is 10,000 permutations.
The example keeps compact per-fit results in memory.

```r
fit <- run_conditional_qtl(
  bigpheno, bigsnp, pheno_coord, design_base, engine = "torch",
  output_dir = NULL, torch_args = list(fdr = 0.05, return_nominal = FALSE)
)
fit$lead         # unconditioned winners, fitted tails, q-values and cutoff
fit$trace        # forward and backward fits, including rejected winners
fit$independent  # retained signals with the forward and final lead IDs
```

Set `torch_args = list(mode = "permutation")` to stop after discovery.
For a subsequent subset, pass `discovery = fit$discovery` and
`subset = c("gene_A", "gene_B")` inside `torch_args`, keeping the original
FBMs, covariates, coordinates and discovery settings. A streamed run also saves
this object as `torch/discovery.rds`. When creating or reusing global discovery,
bigQTL streams a SHA-256 hash of each genotype, response, and applicable paired
covariate backing file. An in-place data edit invalidates reuse even when
the file timestamp is unchanged. This reads each full backing file without
loading the matrix into R memory. Recompute discovery saved before full
FBM content hashing.

Reuse skips marginal permutations and discovery calibration. With
`return_nominal = TRUE`, the run regenerates the per-variant marginal table
from observed values across the original family. Use `return_nominal = FALSE`
to skip that pass and emit only summaries. Keep the FBMs unchanged while
a scan is running.

For loci selected beforehand, pass a table with one cutoff per gene.
The marginal, forward and backward decisions all use that gene's cutoff.

```r
loci <- data.frame(pheno_name = c("gene_A", "gene_B"), threshold = c(0.01, 0.005))
fit <- run_conditional_qtl(
  bigpheno, bigsnp, pheno_coord, design_base, engine = "torch", output_dir = NULL,
  torch_args = list(gene_thresholds = loci, selection_p = "beta",
                    n_perm = 1000L, return_nominal = FALSE)
)
```

Manual selection also supports `"empirical"` and `"nominal"`. Empirical p-values
use the maximum squared correlation across the whole cis window and have minimum
1/(1 + n_perm). Generated permutations are replayable under the R seed. Supply
the same one-based sample-index permutations for matched Python comparisons.
The independent and permutation procedures in `run_conditional_qtl()` default
to the supplied phenotype scale and a minimum of one cis variant. Explicit
preprocessing arguments take precedence.

### Phenotype-specific adjustment

The [paired response QTL vignette](vignettes/torch-paired-cis-qtl.Rmd)
walks through baseline adjustment, saved discovery, independent signals,
gene-specific cutoffs, and joint interaction scans.

Use `torch_args$paired_covariates` to add one adjustment vector per
phenotype to the shared `design_base`. Wrap the matrix in `bigPheno()`,
with sample IDs as row names and target phenotype IDs as column names.
The scan matches both by ID, even when the FBMs store the samples or
phenotypes in different orders. Supply finite numeric values for the
aligned samples. Phenotypes without a column use the shared design alone.

```r
paired <- bigPheno(lead_dosages_by_sample_and_gene)
fit <- marginalQTL(
  bigpheno, bigsnp, pheno_coord, design_base,
  engine = "torch", do_rint = FALSE, min_snps = 1L, output_dir = NULL,
  torch_args = list(paired_covariates = paired)
)
```

Add `mode = "permutation"` for permutation discovery or use the same
option with `mode = "interaction"` and a sample-keyed exposure. Paired
covariates consume one residual degree of freedom for each matched
phenotype. `fit$metadata$paired_phenotypes` identifies the adjusted
phenotypes. Nominal and interaction fits return a named
`fit$metadata$df` vector when paired adjustment is used. Permutation
fits record `df` in the lead table. A SNP fully explained by the
covariates has unavailable association statistics and cannot become the
lead. Its rows carry `fit_status = 1L`.

For independent mapping, supply the paired object to
`run_conditional_qtl(engine = "torch", torch_args = list(mode = "independent",
paired_covariates = paired))` along with the usual phenotype, genotype,
coordinates and shared design arguments. For example, the phenotype can
be post-treatment expression and the paired covariate can be the
corresponding baseline expression for each gene. The baseline enters
discovery, forward scans and all-but-one rescans. To reuse saved discovery,
supply the same paired FBM and settings. This extends tensorQTL v1.0.10,
whose independent mapper accepts a shared design only.

### Cis interactions

For a cis genotype-by-exposure scan, supply the exposure by sample ID. A
sample-by-exposure matrix fits all named columns in one model. Keep the
exposure columns out of the base covariate design to avoid duplicating
main effects.

```r
fit <- marginalQTL(
  bigpheno, bigsnp, pheno_coord, design_base,
  engine = "torch", do_rint = FALSE, min_snps = 1L, output_dir = NULL,
  torch_args = list(mode = "interaction", exposure = exposure_by_sample,
                    device = "cpu", block_bytes = 64 * 1024^2)
)
fit$interaction # genotype, exposure and genotype-by-exposure estimates
fit$lead        # strongest absolute interaction t per phenotype
```

With a single exposure, the interaction MAF filter uses the lower and upper
halves of the aligned samples in exposure order. Its default cutoff is 0.05
in each half. A joint multi-exposure fit reports each interaction conditional
on the other terms and follows tensorQTL's multi-exposure filtering rule.
A singular per-variant joint design stops the scan with the phenotype and
variant IDs. Completed disk output is published after all phenotypes finish.

The torch engines default to CPU. Set `device = "cuda:0"` for the first NVIDIA
GPU or `device = "mps"` for Apple Silicon with an MPS-enabled R torch runtime.
MPS accepts float32. An explicit device request fails if the runtime cannot
use it. `device = "auto"` tries CUDA, then MPS for float32, then CPU.
Inspect `fit$metadata$device` for the resolved device. `block_bytes` controls
tile scratch space; allow additional memory for file-backed pages, covariates,
the torch allocator and collected results. Set `device_block_bytes` when the
accelerator has a smaller scratch budget. The fit reports the effective byte limit
in `metadata$effective_block_bytes`. For larger jobs, supply an output
directory to stream SNP results to Parquet.

Run the GPU fidelity vignettes from a checkout to compare stock tensorQTL
v1.0.10 with bigQTL on GEUVADIS. The first covers nominal and interaction
scans. The second covers permutation discovery, independent signals,
saved discovery and gene-specific thresholds.

- [Nominal and interaction GPU fidelity](vignettes/torch-cis-fidelity.Rmd)
- [Discovery and independent signals GPU fidelity](vignettes/torch-discovery-fidelity.Rmd)

Coordinates use the same assembly and base numbering as the genotype map.
Each interval includes both endpoints and is extended on each side by
`cis_window`. Construct TSS points or strand-dependent intervals beforehand.
`bigPheno(existing_fbm, rowData, colData)` wraps an existing phenotype FBM.

Use `fastqtl_args = list(mode = "permutation", n_perm = 1000)` to
request permutation discovery through the wrappers. `engine = "legacy"`
selects the R workflow. The wrappers return `stepwise`, `allbutone`,
`stepwise_dir` and `allbutone_dir`.

`bigQTL()` and `run_conditional_qtl()` run stepwise and all-but-one scans by
default. For the direct interface, enable these with
`do_conditioning = TRUE, do_allbutone = TRUE`. Step zero reports the
marginal cis scan. Each passing nominal lead (`pvalue < pval_threshold`,
default `1e-3`) becomes a covariate in the next scan. Each scan fits the
original phenotype with the base covariates and all previously selected lead
dosages. Up to `max_steps` additional scans can report passing results (five
by default).
With at least two selected leads, each all-but-one scan adjusts for the other
selected leads so the omitted lead can be tested in the joint model.

Permutation mode runs permutations at step zero. Set
`permute_conditioning = TRUE` to also run them for conditional scans.
Lead `n_perm` records the actual count per stage. Lead Storey q-values use a
smoothed pi0 estimate, falling back to pi0 = 1 when the estimate is invalid.
Stepwise selection uses the nominal threshold at every stage.

SNP rows include `pheno`, `chromosome`, `snp`, `beta`, `se`, `t_stat`,
`pvalue` and `step`. Conditional output adds `analysis`,
`conditioning_snps` and `indep`, the index of the omitted lead in an
all-but-one scan. Read `fit$nominal` for stepwise rows and `fit$allbutone`
for all-but-one rows. Set `return_nominal = FALSE` for the lead summary alone.
`step = 0` is the marginal scan. In stepwise conditioning it counts the
selected variants already in the model; in all-but-one fits it is the number
of other selected variants included as covariates. `indep` identifies which
lead was omitted. SNP and lead tables have one `step` column and no `round`
column; new Parquet partitions use `step=`. The `conditional_rounds` argument
remains a compatibility alias for `max_steps`.
FDR summaries are reported at the lead level. Permutation mode adds the
following SNP columns, with missing values for stages run in nominal mode.

- `cor` is the residual Pearson correlation.
- `p_perm` is the pointwise empirical p-value (EMP1), using each SNP's own
  permutation distribution and counting ties at half weight.
- `p_emp2` is the maxT empirical p-value (EMP2), using each permutation's
  maximum absolute correlation across the cis variants and counting ties in full.
- `p_beta` evaluates the fitted FastQTL locus-wide beta CDF at the SNP's
  effective-DF p-value.

The lead table includes the lead SNP's `p_perm` and `p_emp2`. `p_emp2` is
also the FastQTL-style empirical locus discovery p-value at the lead; there is
no separate `p_empirical` field or duplicate lead calculation. `p_beta` reports
the beta approximation to the same locus-wide null distribution.

EMP1 retains PLINK 1.9 qassoc mperm half-weight ties. `p_emp2` uses FastQTL's
inclusive maximum-absolute-correlation definition, with the existing relative
roundoff guard of eight double-precision machine epsilons. It does not use
PLINK's additional `2^-30` tolerance on squared t statistics. These comparison
rules can differ at numerical boundaries; `p_emp2` is named for the locus-wide
maxT quantity, without promising bit-for-bit PLINK output. The correction
family is the supplied cis locus. The beta fitting inputs and routine are
unchanged. See the [FastQTL comparison](https://github.com/francois-a/fastqtl/blob/3af620bac046b6e4ec06e26c95c7135e6d415c80/src/analysisPermutation.cpp#L82)
and [PLINK EMP1 implementation](https://github.com/chrchang/plink-ng/blob/66bc5af039e03c6a2df93ab518a5f59049125fd9/1.9/plink_assoc.c#L9080-L9116).

With `output_dir`, SNP rows stream to
`fastqtl/nominal/chromosome=<chromosome>/step=<step>/part-*.parquet` for
a marginal scan. Conditional scans use `fastqtl/stepwise` and
`fastqtl/allbutone` with the same partition layout.
`fit$nominal` is a lazy Arrow Dataset when there are SNP rows. The final lead
summary goes to `fastqtl/lead.parquet`. The `fastqtl` subdirectory of
`output_dir` must be empty or absent at the start of each scan. Sort rows
explicitly when the order of a query result matters.

To reopen the SNP dataset later, specify the Hive partition types so labels
such as `"22"` are read as chromosome strings.

```r
saved <- arrow::open_dataset(
  "results/native/fastqtl/nominal",
  partitioning = arrow::hive_partition(
    chromosome = arrow::utf8(), step = arrow::int32(), null_fallback = ""
  )
)
```

`output_rows` sets the maximum rows per output batch (default 1,000,000).
A phenotype with more rows spans multiple batches. `block_bytes` separately
bounds worker scratch. Active loci, the covariate basis, Arrow and Parquet
buffers, and the lead summary also consume memory. Without `output_dir`,
`fit$nominal` is a data frame whose size grows with the number of tested pairs.

Observed regressions call the compiled `bigstatsr::univLinReg5` routine used by
`big_univLinReg`, directly from C++. Both phenotype and genotype values are read
through their FBM pointers inside C++. R aligns IDs and constructs the covariate
basis before the scan. Native code assembles SNP results in Arrow buffers,
and the main R thread imports and writes each finished batch.
No phenotype or SNP vector is extracted by R inside the scan. The compiled
fitter runs on the main R thread because it allocates R objects. Nominal scans
can parallelize SNPs through the fitter's OpenMP support. Permutation scans
reuse the fitted genotype denominators and dispatch shuffles to C++ workers.
A selective direct-residual fallback handles numerical cancellation in nearly
collinear or nearly perfect fits. The compiled header is supplied by the existing
GPL-3 `bigstatsr` dependency, with linear algebra supplied by RcppArmadillo.

The implementation follows FastQTL's effective-DF and beta-fit method using
independently written code. It uses double precision and deterministic streams
keyed by phenotype ID. Equal seeds in the original executable and this engine
produce different permutation sequences. `fixed_permutations` supports paired
numerical checks. Marginal scans break exact correlation ties by distance to the interval and
then by input order. Conditional selection breaks ties by input SNP order. See the [benchmark harness](benchmarks/README.md)
for the pinned tensorQTL sample and reference comparisons.

# Notes

Native output uses Arrow datasets partitioned by chromosome and step. The
legacy engine writes phenotype partitions under `output_dir/stepwise` and
`output_dir/allbutone`.

Conventions & best practices
- File-backed matrices (FBM): All genotype and phenotype data should live on disk as bigstatsr::FBM objects. Avoid materializing large matrices into memory.
- Sample ID matching: design_base rownames must be meaningful sample IDs that appear in both bigsnp$fam$sample.ID and bigpheno$rowData$sample_name.
- Parallelism:
  - ncores: parallelism for inner loops (SNP-level operations)
  - ncores_phenos: parallelism across phenotypes (useful for multi-core servers)
- Set `do_rint = FALSE` in a wrapper to retain the original phenotype scale.
- eigenMT: uses Ledoit–Wolf shrinkage estimator for stable correlation estimates when sample size is limited compared to number of SNPs.

Vignettes & validation
- The repository contains a vignette that validates the R eigenMT implementation against the original Python implementation:
  - vignettes/articles/eigenMT_validation.Rmd
  - Link: https://github.com/ImmuneAxisa/bigQTL/blob/main/vignettes/articles/eigenMT_validation.Rmd
- Note: Interactive chunks in the vignette are set with eval = FALSE and are intended to be run locally.


If you plan to open a pull request:
- Create a branch from main, implement your changes, add tests (where possible), update documentation and vignettes, and open a PR describing the change and rationale.

License & citation
- bigQTL is distributed under GNU GPL version 3. See [LICENSE.md](LICENSE.md)
  and the full license in [COPYING](COPYING). Third-party provenance and
  retained notices are in [inst/COPYRIGHTS](inst/COPYRIGHTS).
- When using results from bigQTL in publications, please cite the repository and include appropriate method description (e.g., eigenMT and Ledoit–Wolf shrinkage references).

Acknowledgements & References
- bigstatsr / bigsnpr — file-backed matrices and genotype utilities
- FastQTL (Ongen et al. 2016), including the François Aguet reference fork —
  locus-wide permutations and beta approximation; source-informed adaptations
  are acknowledged in the C++ files and third-party notices
- eigenMT — multiple-testing correction approach for cis-QTL mapping
- Ledoit & Wolf — shrinkage covariance estimator

Contact
- Repository: https://github.com/ImmuneAxisa/bigQTL
- Issues and feature requests: file an issue in the repository
- For questions, open a discussion or issue detailing your use case and data setup

Notes
- bigQTL is designed for large-scale, production-style QTL analyses where disk-backed storage and memory efficiency are critical. If you are exploring small proofs-of-concept, in-memory approaches may be simpler — but for realistic genotype / phenotype sizes, use FBMs and the provided workflows.

The installed [validation vignette](vignettes/qtl-validation.Rmd) compares nominal
and permutation p-values with FastQTL and PLINK 2 and reports workload-specific
timings. It builds from bundled evidence without downloading data or running
external tools. After installing a built package, open it with
`vignette("qtl-validation", package = "bigQTL")`.

The [licensing review](docs/plans/licensing-review.md) records the adopted
GPL-3 licensing, FastQTL provenance, compiled bigstatsr/rmio contributions,
and source-distribution requirements. Earlier CC BY 4.0 grants remain effective.
