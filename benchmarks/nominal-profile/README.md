# Nominal performance audit

Audit of `75344eb585791ffd7192ca4baf9ba116f0fdb83e`, using the full chr18 GEUVADIS
panel described in [the benchmark report](../results.md). These are diagnostic
measurements from separate, sequential fresh processes, with one analysis worker
and one BLAS thread. They have no warm-up and do not replace the repeated timing
benchmark. The production regression code was unchanged: timers were installed
in a separate source copy and R library.

## Genome-wide output requirement

The 301-feature panel does not establish production output scalability. For
20,000 features with 10,000 cis SNPs each, 200 million result rows require 8 GB
for the five nominal double columns alone, before identifiers, conversion
buffers and copies. Progressive disk output is a requirement for complete
genome-wide statistics; concatenation must stay within bounded batches.

The existing `output_dir` path already writes batches progressively and returns
an Arrow Dataset. Its per-gene R assembly, approximate batching budget, and
oversized-single-gene exception remain gaps. Moving concatenation into C++ must
not replace this with whole-run accumulation. Streaming controls RAM growth;
optional explicit row-retention policies additionally control total disk output.

The [amended output plan](../../docs/plans/progressive-output.md) specifies native
column assembly, bounded buffers and backpressure, progressive Parquet row groups
and shard rotation, lazy R results, oversized-locus spill handling, inference-safe
filtering, writer alternatives, and output-scaling benchmarks. It preserves the
decision to remove checkpoint/resume machinery. This is a plan amendment only.

## Measured costs

The profiled native run took 30.394 elapsed seconds; legacy took 33.193 seconds.
Rprof sampled 28.68 and 31.60 seconds respectively at 10 ms intervals. Sampled
CPU-stack times differ from elapsed timers and must not be added to them.

| Native phase | Elapsed seconds |
|---|---:|
| Stock `bigstatsr::univLinReg5`, 859 calls | 22.952 |
| Other work in `Scan::fit`, including preparation and numerical checks | 0.103 |
| Native-to-R vector conversion and nominal p-values | 0.595 |
| Whole timed nominal C++ branch, six batches | 23.650 |

The first three rows are contained in the last row. No selective residual-vector
fallback was triggered. That fallback handles collinearity and near-perfect fits;
it does not scan input values for missingness.

Rprof attributed 3.14 sampled seconds to native result `rbind`, 1.25 seconds to
Parquet writes (including Arrow conversion), and 0.49 seconds to BH correction.
Those inclusive sampled times describe output work outside the main timed native
branch. Base R row binding is a substantial remaining cost, despite the phenotype
and genotype vectors being read entirely inside C++.

Legacy already spent 21.79 sampled seconds inside the compiled stock kernel,
versus 22.90 seconds for its whole `big_univLinReg` wrapper. Its phenotype loop
was dispatching compiled regressions. Legacy window searches took 3.16 sampled
seconds and Parquet writing 3.14 seconds. Native saves most window-search and
per-phenotype file-writing overhead, while its table binding consumes some of
those savings. These sampled differences are diagnostic, not exact causal
speedup estimates from repeated trials.

## Input checks

Warm medians for the R metadata script were 20 ms for IDs/chromosomes/positions,
3 ms for the design matrix and QR, and 15 ms for cis-window indexing. There is
no raw genotype or phenotype finite/NA scan in the production scan path.
Covariates must be valid; their basis is checked.

An additional microbenchmark exercised six empty native calls with the complete
337,133-variant map, 445 sample indices, and rank-27 design. It retained native
index conversion/bounds checks, design copying/finite checks, and scratch-budget
setup, while omitting phenotype fits and per-task metadata. Ten observations
were 5, 3, 3, 2, 4, 2, 2, 3, 2, 3 ms, with a 3 ms median for all six calls.
This supports retaining these checks; it is not a timing of every task-level
validation statement in isolation.

Inside each fitted pair, scalar checks retain invalid/collinear-fit handling.
Their cost is included in the 0.103 seconds of work outside the stock fitter.
Removing these checks will not produce a material speed gain on this panel.

## Remaining optimization targets

1. **Concatenate result columns directly.** Rebinding the six saved output
   batches after splitting them by phenotype took 2.204–2.337 seconds with base
   `rbind`, 0.660–0.714 seconds with row-name construction disabled, and
   0.055–0.062 seconds with direct column concatenation. Three observations per
   method excluded file reads. All column values/types and order were identical
   after discarding row names. This is a microbenchmark, not an implemented or
   measured end-to-end scan improvement. Native currently uses unnamed lists;
   the split lists in this experiment are named, so its base timing should not
   be treated as an exact reproduction of the in-scan `rbind` timing.
2. **Reuse genotype covariate calculations across overlapping windows.** There
   are 2,927,819 pairs but only 337,133 unique variants, all used at least once:
   mean 8.684 uses per variant, maximum 26. The stock kernel calculates `U' g`
   and `g' g - ||U' g||²` afresh for every phenotype–variant pair. At 445 samples
   and rank 27 this entails about 35.18 billion genotype-by-covariate products,
   versus 4.05 billion for one calculation per unique variant. This is an
   operation count from source and window overlap, not a measured subdivision
   of kernel time or an 8.68-fold runtime prediction.

With common sample rows and covariates, the adjusted genotype sum of squares is
shared across phenotypes. Caching one double per variant costs about 2.57 MiB;
caching all 27 projection coefficients costs about 69.45 MiB. The phenotype
numerator can still be computed from the original genotype and the residualized
phenotype. Cache validity must follow sample order and design, including any
phenotype-specific conditioning. The unmodified stock `univLinReg5` API has no
hook for these precomputed quantities. This requires an explicit kernel extension
with parity tests, while retaining the same OLS equations and stock FBM accessors.
It has not been introduced as part of this audit.

## Reproduction

Run from the repository root with the prepared 301-phenotype data. Keep inputs
and output libraries outside the source tree. Set the same single-thread
settings as the main benchmark. For R stack sampling:

```sh
export BIGQTL_BENCH_MAP_DOSAGES=1
export BIGQTL_BENCH_PROFILE_METHOD=native_nominal_parquet
export BIGQTL_BENCH_RPROF_FILE=/tmp/native.Rprof
Rscript benchmarks/run_geuvadis.R /path/to/genes-301-window-1000000
Rscript -e 'print(summaryRprof("/tmp/native.Rprof")$by.total)'
```

Repeat with `current_nominal_parquet` and a different profile file for legacy.
For elapsed C++ phase counters, copy the source tree to a temporary directory,
apply `timers.patch` there with `git apply`, and install that copy into a separate
R library. The patch is nominal-only diagnostic instrumentation; use one worker.
Set `R_LIBS` to that library and rerun the native profile. The emitted columns
are in [native-phases.tsv](native-phases.tsv).

```sh
Rscript benchmarks/nominal-profile/metadata.R /path/to/genes-301-window-1000000
Rscript benchmarks/nominal-profile/result-bind.R /path/to/run/profile/fastqtl
```

[summary.json](summary.json) records the measurements and operation counts.
The CSVs contain the inclusive/self Rprof summaries. No genotype or phenotype
data are committed.
