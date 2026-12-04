# GEUVADIS cis benchmark results

The benchmark uses the public tensorQTL GEUVADIS example at commit `0c4db65a0cdc47f3b824ae530b89d270ef5e0096`. Both R backends and the reference FastQTL v2.184_gtex use the same 445 samples, 26 covariates, float32 ALT dosages, supplied expression scale, and inclusive ±1 Mb windows. The eight-phenotype panel has 9,047 variants and 61,550 cis pairs. The all-chr18 workload has 301 phenotypes, 337,133 variants, and 2,927,819 cis pairs. [Reproduction commands](README.md)

The measurements use a Linux x86-64 cloud VM on an AMD EPYC 9V74 host with a two-CPU quota, an 8 GiB cgroup memory limit, and overlay storage. R 4.5.3 uses OpenBLAS 0.3.34, and bigQTL was built with GCC 16.2.0. Each method uses one analysis worker and one BLAS thread. Timed repeats follow a warm-up and report elapsed wall time. The initial benchmark workloads ran concurrently, which can add wall-time variation on this VM. The current stock-accessor measurements below ran sequentially. VCF/BED preparation and loading the FBMs are separate from the mapping times. The independent-stream FastQTL comparison gates lead identity and cis counts, while the nominal comparisons use pair IDs, beta, standard error, and log-scale p-values.

## Canonical empirical locus p-value

Current output uses one FastQTL-style inclusive absolute-correlation calculation
for `p_emp2`, evaluated at each SNP and shared with its lead summary. The redundant
lead `p_empirical` field has been removed. The existing relative roundoff guard
of eight double-precision machine epsilons is retained; PLINK's larger squared-t
tolerance is no longer used for this field. EMP1's PLINK-style half ties and the
beta fitting inputs are unchanged. Archived comparisons below retain their
original schemas/rules and source-build records; numerical-boundary counts can
differ from those earlier records. The validation vignette documents the naming
and tie-rule distinction. Fixed-seed beta p-values, shapes and effective DF
were bit-identical before/after this cleanup. All 500 assertions passed without
failures or skips, and `R CMD check` including vignette rebuilding was Status: OK.

## FastQTL and PLINK validation vignette

The installed `qtl-validation` vignette bundles compact evidence and plots so it
builds offline. A current-build FastQTL nominal recheck matched all 61,550 pairs
and eight lead variants. Maximum absolute differences were 2.1831e-6 in log10 p,
5.2429e-7 in beta and 5.0137e-7 in SE, consistent with numerical/printed CLI
precision. Earlier independent-stream FastQTL beta/empirical comparisons remain
labelled separately. [Current FastQTL check](fastqtl-current-nominal.json)

PLINK 2 v2.0.0-b.1.5LM (30 Nov 2026) was installed and compared using the same
445 samples, 26 covariates, ALT coding and per-feature cis lists. All 4,025,915
input dosage entries matched exactly; this panel's values are integral, so the
comparison does not cover fractional dosages. All 61,550 nominal pairs and eight
leads matched, with maximum absolute log10 p difference 2.1595e-6. At 1,000
independent permutations, EMP1 correlation was 0.998207. EMP2 correlation was
0.999920 overall and 0.999740 among the 1,872 pairs below one in either tool.
Mean absolute differences were 0.013544 for EMP1 and 0.005559 for unsaturated
EMP2. PLINK has no matching FastQTL beta approximation in its max(T) report.

| Eight-feature mode | bigQTL median s | PLINK 2 median s |
|---|---:|---:|
| Nominal | 0.527 | 0.339 |
| 1,000 permutations | 25.288 | 57.984 |

Each mode ran one warm-up and three timed repeats in randomized sequential order
with one analysis/BLAS/Arrow thread. Native starts from prepared FBMs and returns
in memory; PLINK includes eight process launches, PGEN/input parsing and TSV
writing, with each process testing exactly one locus. Setup/conversion is
separate. These are workflow timings, not isolated kernel speed measurements.
[PLINK design, ranges and reproduction](plink-geuvadis.md) ·
[Run record](plink-results.json) · [Paired rows](plink-nominal-pairs.csv.gz)

## Native joint stepwise and all-but-one conditioning

The conditioning port fits the original phenotype jointly with the supplied
covariates and all selected genotype dosages. C++ owns stepwise selection,
stopping and all-but-one refits, including rank/DF updates. Conditional
permutations default to off (`permute_conditioning = FALSE`); optional initial
permutation inference remains available. Wrappers again default to five phenotype
PCs, five genotype PCs (`bigQTL`) and RINT, and dispatch to the native engine while
returning the legacy four fields. The low-level `fastqtl_cis` defaults still use
supplied covariates/phenotypes. SNP BH remains removed and output remains chunked.

A quick legacy screen ranked cached marginal leads, then tested those features
with RINT and joint conditioning. The first four features all had multiple
selected signals: ENSG00000263753.7, ENSG00000168461.12, ENSG00000242550.5 and
ENSG00000166401.14. They yielded 22 selected signals (6, 6, 4 and 6) under
`p < 0.001`; three reached the cap of five additional steps. These are selected
signals under that procedure, not a claim that the capped searches are exhaustive.

The subset contains 445 samples, 43,567 feature–variant pairs before conditioning,
and 26 supplied covariates. Both engines used RINT and identical designs and
stopping settings. PCA was not repeated inside this conditioning benchmark.
One warm-up and three fresh-process timed repeats per engine ran in randomized
sequential order with one analysis worker, BLAS thread and Arrow thread. Times
include RINT, all scans and Parquet output/opening, and exclude input/FBM setup.
Peak RSS was not sampled in this quick subset benchmark.

| Joint conditioning path | Median seconds | Range seconds |
|---|---:|---:|
| Legacy R workflow | 5.898 | 5.846–5.915 |
| Native C++ workflow | 5.460 | 5.389–5.479 |

The native workflow took 7.4% less elapsed time (1.08× throughput). An initial
native build collected R garbage after every small conditional file and took
12.610 seconds median. Row-amortized collection reduced that overhead; all
45 native files, including the lead summary, remained byte-identical across
those builds. Legacy writes eight files on this subset and retains its BH column,
so the comparison covers the respective complete workflows/output schemas.

All 22 selections and all 240,322 stepwise plus 240,322 all-but-one keys matched.
Independent QR checks identified 372 singular rows; native output retains their
keys with missing statistics. Outside these rows, maximum absolute differences
against legacy were 4.58 × 10⁻¹³ in beta, 3.86 × 10⁻¹³ in SE, 1.36 × 10⁻¹² in t,
and 4.35 × 10⁻¹³ in p. All 44 selected output models independently agreed with
`lm`, with maximum absolute p-value difference 2.42 × 10⁻¹⁶.

The full suite passed 449 assertions with no failures or skips and
`R CMD check` completed with Status: OK. Tests cover correlated signals, direct
joint-model/DF equivalence, all-but-one refits, stopping/caps, both conditional
permutation settings, wrapper defaults, ties/collinearity and disabled R-side FBM
extraction. [Feature selection, reproduction and caveats](geuvadis-joint.md) ·
[Final runs](geuvadis-joint-results.json) · [Initial collection baseline](geuvadis-joint-pre-gc.json)

## Earlier native Arrow C Data output and row-based flushing

The new output path assembles SNP columns in C++ and imports native buffers
through Arrow's C Data Interface. It writes synchronous Parquet chunks under
Hive chromosome/round partitions. `output_rows` defaults to 1,000,000 rows per
chunk; a locus can span files while retaining the same complete-locus inference.
SNP-wise BH and the `fdr` column are removed. A chromosome string column is added.
Lead Storey q-values remain. The compiled stock bigstatsr regression and stock
FBM accessors are unchanged. The output changes do not add a libarrow C++ linking
dependency or a missing-value scan.

Fresh-process measurements used the full 301-phenotype chr18 panel with
2,927,819 cis pairs, one warm-up per method and three timed repeats in randomized
sequential order. Analysis workers and BLAS threads were set to one. Mapping
elapsed times include result assembly and disk output, excluding FBM setup.
Peak RSS was sampled for the complete R process tree, including setup; it is
not a kernel-only memory measurement. [Run record](arrow-output-nominal.json)

| Method | Median seconds | Range seconds | Median peak RSS MiB | Output MiB | Files |
|---|---:|---:|---:|---:|---:|
| Vanilla bigQTL, Parquet | 33.334 | 32.406–33.457 | 925.2 | 109.48 | 301 |
| Previous native output, Parquet | 29.534 | 29.431–30.088 | 1,186.2 | 98.44 | 7 |
| Native Arrow output, Parquet | 26.369 | 26.170–26.398 | 1,016.1 | 97.76 | 6 |

The new path took 20.9% less elapsed time than vanilla bigQTL and 10.7% less
than the previous native output. Its median peak RSS was 14.3% lower than the
previous native path, while remaining higher than vanilla on this workload.
These measurements cover the combined output refactor and BH removal; they do
not isolate the C Data Interface's effect. Output schemas differ as described
above, and Parquet writing/compression settings remain the existing defaults.

All 2,927,819 keyed SNP rows matched the previous native output exactly in beta,
SE, signed t statistic and nominal p-value. All 301 native lead rows also matched
exactly. Against vanilla bigQTL, maximum absolute differences were 3.43 × 10⁻¹³
in beta, 9.09 × 10⁻¹⁴ in SE, and 4.33 × 10⁻¹² in log10 p. The five SNP files
contained 1,000,000, 274,063, 1,000,000, 188,340 and 465,416 rows, each at or below
the configured threshold; the sixth file is the lead table.

The full test suite passed 284 assertions with no failures or skips, including
the pinned FastQTL reference. `R CMD check` completed with Status: OK. Tests cover
exact statistics across chunk sizes/workers, a locus split into several files,
Unicode and encoded chromosome labels, garbage collection during writes, and
writer failure cleanup followed by a successful subsequent scan. The row limit
bounds output chunk rows; active locus state, computation scratch, strings and
writer buffers still contribute to total memory.

A separate eight-phenotype check used 1,000 permutations and the same seed in
both native implementations. All 61,550 SNP rows matched exactly in beta, SE,
signed t, nominal p, correlation, EMP1, locus-beta p and EMP2, and all eight lead
rows matched exactly. One observed run took 25.378 seconds with Arrow output and
25.469 seconds with the previous output path; this is a validation observation,
not a repeated permutation speed comparison. [Permutation record](arrow-output-permutation.json)

## Earlier stock-accessor scan and SNP-wise permutation reports

The scan now uses bigstatsr's stock FBM and code256 accessors, with the compiled
`univLinReg5` observed regression. Inputs are required to be finite and pre-imputed.
Nominal output omits `log_p` and `cor`. Streaming writes the SNP and lead result
files. Checkpoint, resume, manifest and lock handling have been removed from the
scan. The benchmark JSON files record reproducibility information only.

The 301-phenotype nominal benchmark covers 445 donors, 26 covariates and
2,927,819 cis pairs. It ran one warm-up followed by two timed repeats of each
method in randomized order, sequentially on the shared VM, with one analysis
worker and one BLAS thread. These are elapsed mapping times, including output
where requested. [Run records](stock-accessors-nominal.json)

| Method | Median seconds | Range seconds | Output MiB |
|---|---:|---:|---:|
| Existing bigQTL nominal, Parquet | 31.177 | 29.791–32.563 | 109.48 |
| Native nominal, Parquet | 28.674 | 28.312–29.036 | 98.44 |
| Native nominal, memory | 27.841 | 26.914–28.768 | 0 |

The native Parquet scan took 8.0% less elapsed time, corresponding to 8.7%
higher throughput. All 2,927,819 pairs matched. The maximum absolute differences
against existing bigQTL were 3.43 × 10⁻¹³ in beta, 9.09 × 10⁻¹⁴ in standard
error, and 4.33 × 10⁻¹² in log10 p. Native in-memory and Parquet results agreed
exactly on the compared fields. Two repeats on a shared VM provide a timing
estimate, with the ranges reported above.

The eight-phenotype permutation panel produces 61,550 SNP rows containing
`p_perm` (PLINK 1.9 pointwise EMP1), `p_beta` (the shared FastQTL locus-wide beta
fit evaluated at each SNP), and `p_emp2` (locus maxT EMP2). The explicit
fixed-permutation regression oracle checks EMP1 and EMP2, including their tie
conventions. The same locus beta shapes and effective degrees of freedom are
used for all SNPs of a phenotype. EMP2 uses the maximum statistic in each
permutation across the cis SNPs, with that locus as the correction family.
[PLINK source](https://github.com/chrchang/plink-ng/blob/66bc5af039e03c6a2df93ab518a5f59049125fd9/1.9/plink_assoc.c#L9080-L9116)

With 1,000 permutations, all 61,550 rows had finite permutation p-values and
EMP2 was at least EMP1 for every row. All eight lead variants and cis counts
matched the saved FastQTL reference. Native lead beta-adjusted p-values agreed
with the previous native implementation to a maximum log10 difference of
1.25 × 10⁻¹². One warm-up and one timed Parquet run completed successfully,
with the timed run taking 25.624 seconds. This is a validation run with a single
timed observation. [Run records](snp-permutation-reports.json)

The following rows illustrate the output. [CSV](snp-permutation-example.csv)

| SNP for ENSG00000263006.6 | Nominal p | EMP1 `p_perm` | Locus-beta `p_beta` | EMP2 `p_emp2` |
|---|---:|---:|---:|---:|
| chr18_112535_G_A_b38 | 4.05e-44 | 0.000999 | 1.13e-37 | 0.000999 |
| chr18_111778_G_A_b38 | 0.0009985 | 0.000999 | 0.86324 | 0.86513 |
| chr18_1060044_C_A_b38 | 0.04994 | 0.05794 | 1 | 1 |

## Nominal performance audit

A separate diagnostic profile found 22.952 elapsed seconds in the stock fitter,
0.103 seconds in other per-phenotype C++ fitting work, and 0.595 seconds in native
result conversion/p-value calculation. Rprof identified 3.14 sampled seconds of
base R result binding. R metadata, design and window preparation took about
38 ms in total; six empty native calls with the full map took a median 3 ms.
There is no raw genotype/phenotype missingness scan. Each unique variant occurs
in 8.684 phenotype windows on average, and the stock fitter repeats its genotype
covariate projection for each occurrence. Faster result concatenation and reuse
of these projections are the remaining targets. These diagnostic observations
do not replace the repeated benchmark above. [Full audit, limitations and
reproduction](nominal-profile/README.md)

## Earlier compiled-kernel refactor

The current backend invokes the compiled `bigstatsr::univLinReg5` routine for observed regressions. C++ reads phenotype and genotype FBMs directly. Permutation workers reuse the fitted genotype denominators and retain the same locus-wide inference. A regression test disables R-side FBM extraction and runs nominal, permutation and conditional scans successfully.

Fresh final-build measurements ran each method sequentially with one worker and one BLAS thread, one warm-up and two timed repetitions. The nominal workload contains all 301 phenotypes and 2,927,819 pairs. [Run records](univlinreg-refactor.json)

| Method | Median seconds | Range seconds |
|---|---:|---:|
| Current bigQTL nominal, Parquet | 32.4085 | 32.408–32.409 |
| Refactored native nominal, Parquet | 37.292 | 36.559–38.025 |
| Refactored native permutation, eight phenotypes, 1,000 shuffles | 25.173 | 25.090–25.256 |

The nominal mapping time improved from 55.55 seconds in the initial implementation to 37.292 seconds in the fresh final-build measurement. These runs happened at different times on the shared VM. Against the fresh current-bigQTL baseline, the complete native nominal path remains 15.1% slower. The permutation run gives a final-build timing, with the original FastQTL comparison retained below as historical context.

The final nominal outputs matched all 2,927,819 pairs in the freshly measured existing-bigQTL output. Maximum absolute differences were 1.23 × 10⁻¹³ in beta, 3.75 × 10⁻¹⁴ in standard error, and 1.24 × 10⁻¹² in log10 p. [Nominal parity](univlinreg-parity.csv)

All eight permutation leads and cis counts matched the saved FastQTL results. Beta-adjusted log-scale Pearson correlation remains 0.999854, with Spearman correlation 1.000. The original and refactored native beta p-values agree to numerical precision with the same phenotype-keyed streams. The suite also compares against FastQTL with identical supplied permutations. [Permutation comparison](univlinreg-permutation-comparison.csv)

Reproduce the final nominal timings with the preparation commands in the README, then set `BIGQTL_BENCH_MAP_DOSAGES=1`, `BIGQTL_BENCH_NOMINAL_ONLY=1`, `BIGQTL_BENCH_REPEATS=2` and `BIGQTL_BENCH_METHODS=native_nominal_parquet`. Run again with `BIGQTL_BENCH_METHODS=current_nominal_parquet`. For the final permutation timing, select `native_permutation_memory` on the eight-phenotype panel with 1,000 permutations and nominal-only mode unset. Each recorded run exited successfully.

## Earlier implementation on eight chr18 phenotypes

Five timed repeats after one warm-up. The already-cached inputs took 2.34 s to prepare, plus 1.18 s for the optional FastQTL export and indexing. FBM setup took 1.40 s. Output sizes include files created by each method, including logs or metadata where applicable. Permutation throughput counts cis pairs per second at 1,000 shuffles per phenotype. [Run manifest](geuvadis-8-run.json)

| Method | Median s | Range s | Phenotypes/s | Cis pairs/s | Output MiB |
|---|---:|---:|---:|---:|---:|
| Current nominal, memory | 0.67 | 0.62–0.80 | 11.89 | 91,456 | 0.000 |
| Current nominal, Parquet | 0.77 | 0.66–0.96 | 10.38 | 79,831 | 2.414 |
| Native nominal, batched, memory | 1.14 | 1.10–1.16 | 7.04 | 54,181 | 0.000 |
| Native nominal, one phenotype per call, memory | 1.14 | 1.06–1.23 | 7.01 | 53,944 | 0.000 |
| Native nominal, Parquet | 1.23 | 1.14–1.30 | 6.53 | 50,204 | 3.123 |
| FastQTL nominal, TSV | 1.16 | 1.00–1.27 | 6.87 | 52,878 | 5.416 |
| Native permutation, memory | 25.91 | 25.45–26.68 | 0.31 | 2,375 | 0.000 |
| Native permutation, Parquet | 25.92 | 25.67–26.15 | 0.31 | 2,374 | 0.202 |
| FastQTL permutation, TSV | 30.64 | 27.09–31.69 | 0.26 | 2,009 | 0.004 |

All nominal comparators matched 61,550 of 61,550 pairs. The largest differences against FastQTL were 5.24 × 10⁻⁷ in beta, 5.01 × 10⁻⁷ in standard error, and 2.18 × 10⁻⁶ in log10 p. Against current bigQTL, the largest log10 p difference was 2.35 × 10⁻¹³. Native batched, unbatched, and Parquet nominal results agreed exactly on the compared fields.

FastQTL and native bigQTL agreed on all eight permutation leads and cis counts. The largest absolute difference in lead log10 nominal p was 6.19 × 10⁻⁷. The empirical p-values differed by at most one exceedance, allowing for CLI rounding. The largest absolute difference in log10 beta-adjusted p was 0.449 with independent permutation streams.

Native nominal Parquet took 1.59× as long as current bigQTL on this panel. Native permutation memory throughput was 1.18× FastQTL CLI throughput, with mapping wall times of 25.91 s and 30.64 s respectively.

Separate fresh-process profiles sampled peak process-tree RSS of 319 MiB for current bigQTL nominal Parquet, 334 MiB for native nominal Parquet, and 231 MiB for the nominal CLI harness. The permutation profiles each peaked at 231 MiB for native in-memory and the CLI harness. These measurements include startup and FBM setup. The CLI profiles include the R controller as well as FastQTL. The sampler counts shared resident pages in each process.

## Earlier implementation on all 301 chr18 phenotypes

Two timed nominal repeats after one warm-up. Preparing the FBM inputs from the cached files took 29.13 s, and FBM setup in R took 14.41 s. The optional FastQTL export and indexing took 93.44 s. [Run manifest](geuvadis-301-run.json)

| Method | Median s | Range s | Phenotypes/s | Cis pairs/s | Output MiB |
|---|---:|---:|---:|---:|---:|
| Current nominal, memory | 31.19 | 29.33–33.06 | 9.68 | 94,194 | 0.000 |
| Current nominal, Parquet | 37.19 | 33.51–40.88 | 8.17 | 79,497 | 109.484 |
| Native nominal, batched, memory | 56.42 | 52.98–59.87 | 5.35 | 52,083 | 0.000 |
| Native nominal, one phenotype per call, memory | 66.51 | 53.77–79.25 | 4.70 | 45,698 | 0.000 |
| Native nominal, Parquet | 55.55 | 55.33–55.77 | 5.42 | 52,707 | 141.907 |
| FastQTL nominal, TSV | 39.28 | 36.85–41.72 | 7.69 | 74,820 | 262.071 |

Native nominal Parquet took 1.49× as long as current bigQTL. Batching reduced native in-memory scan time by 15% compared with one phenotype per native call. The native engine fell short of the provisional 2× nominal throughput target on both public-data workloads.

All nominal comparators matched 2,927,819 of 2,927,819 pairs. The largest differences against FastQTL were 5.02 × 10⁻⁶ in beta, 5.09 × 10⁻⁷ in standard error, and 2.70 × 10⁻⁶ in log10 p. Against current bigQTL, the largest log10 p difference was 7.11 × 10⁻¹³. Native batched, unbatched, and Parquet nominal results agreed exactly on the compared fields. The entire harness peaked at 4.67 GiB of sampled process-tree RSS, including output retained for parity checks.

Both timed harness runs wrote all measurements and passed their parity gates. Rscript then exited with a trailing parse error after the script was edited during execution. Independent checks of the emitted tables passed, and the finalized harness ran to exit zero on the eight-phenotype panel with a single timed repeat at 10 permutations. Detailed CPU and Linux I/O counters were enabled for that smoke run.

## Direct comparison of permutation p-values

Across the eight saved gene-level comparisons at 1,000 independent permutations, Pearson correlation of the beta-adjusted −log10 p-values was 0.999854, Spearman correlation was 1.000, and Pearson correlation of the raw beta-adjusted p-values was 0.999600. Removing the strongest association left log-scale Pearson correlation of 0.999078. The median absolute log10 difference was 0.072602 (1.18-fold), and the largest was 0.449436 (2.81-fold). These eight genes span a wide significance range, so correlation alone gives limited evidence about tail calibration.

Six empirical p-values in each implementation hit the 1/1001 floor with zero exceedances. For the other two genes, empirical p-values were 0.576424 versus 0.577423 and 0.146853 versus 0.147852 (native versus FastQTL, allowing for CLI rounding). Each shuffle is applied once to the phenotype across donors and used against every cis SNP. The empirical gene-level p-value counts permutations whose strongest cis association exceeds the observed strongest cis association. The beta approximation fits the distribution of these locus-wide permutation extremes.
