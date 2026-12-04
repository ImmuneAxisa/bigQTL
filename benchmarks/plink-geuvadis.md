# PLINK 2 comparison on GEUVADIS chromosome 18

The benchmark uses the eight-feature panel from `prepare_geuvadis.R`. It
fits additive linear models to 61,550 variants and feature pairs across 445
samples, with an intercept and the 26 supplied covariates. It uses the
prepared expression values directly and includes variants within 1 Mb of
each feature's TSS, including the endpoints.

PLINK 2 subsets the original PGEN once to the 9,047 variants used by both
tools. bigQTL maps the float32 ALT dosages decoded from the same PGEN.
The benchmark uses `omit-ref` so PLINK 2 also reports the ALT-allele effect.
The historical Python `pgenlib` check confirmed exact equality across all 4,025,915 dosage values
after PLINK 2 subsetting. The source values on this panel were already 0, 1
or 2, with no imputations. This comparison therefore covers integral
dosages, even though both tools use dosage-capable inputs.

PLINK 2 runs `--glm omit-ref hide-covar` once for each feature against
its cis SNP list. The permutation run adds `mperm=1000`. Both tools
shuffle the supplied expression values and account for the covariates in
each permuted association. With complete observations and a fixed design,
ranking by the absolute Wald statistic and ranking by absolute partial
correlation give the same ordering. EMP1 compares each SNP with its own
permuted statistic; EMP2 compares it with the most extreme cis SNP in each
shuffle. Independent random number streams and implementation-specific tie
tolerances can produce differences in these empirical estimates. The
permutation comparison covers EMP1 and EMP2. PLINK 2's max(T) report has no
FastQTL beta-fit result.

The runner does one warm-up and three timed repeats in each mode with randomized method order, one
analysis thread and single-threaded BLAS/Arrow. The PLINK 2 wall time includes
eight serial process launches, reading the panel PGEN and tabular inputs,
and writing association reports. The bigQTL wall time is one
`fastqtl_cis()` call on the prepared file-backed inputs, returning the
results in memory. PGEN subsetting and input setup are recorded separately.
The benchmark measures the time for each workflow to return its results
on this panel.

## Recorded agreement and timing

All eight lead variants and 61,550 pairs matched. Maximum absolute differences
were 2.1595e-6 in log10 p, 4.9998e-7 in beta and 4.9999e-7 in SE, consistent with
the printed precision of the PLINK reports. On 1,000 independent permutations,
EMP1 Pearson correlation was 0.998207 with mean absolute difference 0.013544.
EMP2 correlation was 0.999920 overall, where most values are one; among the
1,872 pairs below one in either tool, correlation was 0.999740 and mean absolute
difference 0.005559. These are Monte Carlo comparisons, not identical shuffles.

| Mode | bigQTL median s (range) | PLINK 2 median s (range) |
|---|---:|---:|
| nominal | 0.527 (0.493–0.538) | 0.339 (0.327–0.352) |
| permutation | 25.288 (25.158–25.521) | 57.984 (57.950–58.866) |

PLINK was faster nominally on this panel; bigQTL was faster with permutations.
The table compares the different workflow scopes described above.
[Run record](plink-results.json) · [Full paired rows](plink-nominal-pairs.csv.gz) ·
[Exact input dosage check](plink-dosage-check.json)

## Reproduce

The recorded binary is PLINK v2.0.0-b.1.5LM (30 Nov 2026).
The Linux x86-64 release archive has SHA-256
`7565933c1598937cb6bc610461eb5f3b90b6ae786ea09a14ab4ff08b24134051`.
The extracted executable has SHA-256
`6383e2c71afd3511f83fe73e51733c29fe5fa5f50e09b46defab783efa0d09b3`.
[PLINK 2 release archive](https://github.com/chrchang/plink-ng/releases/download/v2.0.0-b.1.5/plink2_linux_x86_64.zip)

Prepare the eight-feature panel as described in [README.md](README.md) and
use the original chromosome 18 PGEN prefix from the source cache.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  Rscript benchmarks/run_plink_geuvadis.R \
    /path/to/genes-8-window-1000000 \
    /path/to/assets/GEUVADIS.445_samples.GRCh38.20170504.maf01.filtered.nodup.chr18 \
    /path/to/plink2 /path/to/new/output-dir
```

The runner writes `plink-results.json` with run-level timings, nominal
agreement, empirical error summaries, and the per-feature lead
comparisons. `plink-nominal-pairs.csv.gz` contains the joined nominal and
empirical statistics for every variant and feature pair.

The exact decoded-input check can be rerun after preparing the PLINK panel:

```sh
Rscript benchmarks/check_plink_dosages.R /path/to/genes-8-window-1000000 \
  /path/to/output/panel /path/to/dosage-check.json
```

## Current naming and comparison rule

These recorded comparisons predate the empirical-field cleanup. Current
`p_emp2` uses the FastQTL-style inclusive absolute-correlation comparison
(with the existing eight-machine-epsilon relative roundoff guard), omitting
PLINK's larger squared-t tolerance. It is also the lead's empirical locus
p-value; `p_empirical` is removed. EMP1 and beta fitting are unchanged.
Numerical-boundary counts can differ from this archived build.

The current preparation/checking path uses R `pgenlibr` 0.7.1. Its decoded
inputs and dosage-check report match the historical Python outputs byte for
byte. The benchmark measurements above have not been rerun for this port.
