# GEUVADIS cis benchmark results

The benchmark uses the public tensorQTL GEUVADIS example at commit `0c4db65a0cdc47f3b824ae530b89d270ef5e0096`. Both R backends and the reference FastQTL v2.184_gtex use the same 445 samples, 26 covariates, float32 ALT dosages, supplied expression scale, and inclusive ±1 Mb windows. The eight-phenotype panel has 9,047 variants and 61,550 cis pairs. The all-chr18 workload has 301 phenotypes, 337,133 variants, and 2,927,819 cis pairs. [Reproduction commands](README.md)

The measurements use a Linux x86-64 cloud VM on an AMD EPYC 9V74 host with a two-CPU quota, an 8 GiB cgroup memory limit, and overlay storage. R 4.5.3 uses OpenBLAS 0.3.34, and bigQTL was built with GCC 16.2.0. Each method uses one analysis worker and one BLAS thread. Timed repeats follow a warm-up and report elapsed wall time. The two benchmark workloads ran concurrently, which can add wall-time variation on this VM. VCF/BED preparation and loading the FBMs are separate from the mapping times. The independent-stream FastQTL comparison gates lead identity and cis counts, while the nominal comparisons use pair IDs, beta, standard error, and log-scale p-values.

## Compiled bigstatsr regression kernel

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
