# GEUVADIS chr18 joint conditioning benchmark

The benchmark uses the tensorQTL GEUVADIS chromosome 18 cache with 445 samples, 337,133 dosage variants, 301 candidate expression features, and 26 supplied covariates. Both engines use a ±1 Mb cis window, RINT for each phenotype, a minimum of 20 cis variants, and a nominal stopping threshold of `p < 0.001`. We ranked the cached untransformed marginal leads by p value and feature ID, then applied the legacy RINT stepwise model in that order. The first four features all had at least two selected variants and became the benchmark subset.

| Feature | Cis variants | Selected variants | Stepwise rows | All-but-one rows |
| --- | ---: | ---: | ---: | ---: |
| ENSG00000263753.7 | 10,948 | 6 | 65,688 | 65,688 |
| ENSG00000168461.12 | 11,456 | 6 | 68,736 | 68,736 |
| ENSG00000242550.5 | 10,540 | 4 | 42,160 | 42,160 |
| ENSG00000166401.14 | 10,623 | 6 | 63,738 | 63,738 |
| **Total** | **43,567** | **22** | **240,322** | **240,322** |

Three features reached the limit of five additional steps after the marginal lead. The nominal threshold defines selected signals for this benchmark. The selection manifest records the screening and joint p values, variant IDs, input asset hashes, and stopping settings. [Selection manifest](geuvadis-joint-selection.json)

Both engines used the supplied covariate matrix directly with one analysis worker and one thread each for BLAS and Arrow. Each invocation ran in a fresh R process. The elapsed time includes RINT, the marginal and conditional scans, and writing and opening the Parquet datasets. An untimed warmup per engine preceded three sequential timed runs per engine, with engine order randomized within each repeat. Input parsing and file-backed matrix setup were timed separately. The legacy output includes per-scan BH-adjusted p values, so the timings compare the full workflows and their respective output schemas.

## Timings and agreement

The final native engine completed the full workflow in a median of **5.460 s** versus **5.898 s** for legacy, a **1.08× speedup**. File parsing and FBM setup took 2.00 to 2.38 s per run and were tracked separately.

| Build | Warmup (s) | Timed runs (s) | Median (s) |
| --- | ---: | --- | ---: |
| Legacy, initial comparison | 5.887 | 5.811, 5.751, 5.724 | 5.751 |
| Native, per-file garbage collection | 12.987 | 13.184, 12.475, 12.610 | 12.610 |
| Legacy, final comparison | 6.340 | 5.898, 5.846, 5.915 | 5.898 |
| Native, final build | 5.432 | 5.479, 5.460, 5.389 | 5.460 |

The initial native build ran R garbage collection after every streamed Parquet part. The final build collects after each native call or once pending rows reach the output chunk limit. That reduced native median elapsed time by a factor of 2.31. All 45 native Parquet files, including the lead table, were byte-identical across the two builds. [Initial timing and parity manifest](geuvadis-joint-pre-gc.json) · [Final timing and parity manifest](geuvadis-joint-results.json)

Both engines selected the same 22 variants in the same order. Their emitted keys matched for all 480,644 rows, including 148 stepwise and 224 all-but-one rows where the test variant lay in the span of the design. An independent QR fit confirmed that these 372 columns had a residual norm at most `4.22e-16` times the larger of their centered norm and one. The native engine retained the rows with missing statistics. For 187 of these rows the legacy engine returned a finite p value.

| Stage | Estimable rows | Max abs. beta difference | Max abs. SE difference | Max abs. t difference | Max abs. p difference |
| --- | ---: | ---: | ---: | ---: | ---: |
| Stepwise | 240,174 | 3.97e-13 | 3.67e-13 | 1.10e-12 | 2.76e-13 |
| All-but-one | 240,098 | 4.58e-13 | 3.86e-13 | 1.36e-12 | 4.35e-13 |

Direct `lm()` fits for each of the 22 selected variants in both stages agreed with the native engine to a maximum absolute beta difference of `9.41e-15` and p-value difference of `2.42e-16`.

## Reproduce

Run from the package root with the archived legacy build from `39daea9` and the final native build from `1063be3`. The timing manifests include SHA-256 hashes for the compiled libraries and installed R databases. Use the lead file from the previous-native arm of the Arrow nominal benchmark for ranking. The cache's dosage file is mapped read-only. [Arrow nominal benchmark](arrow-output-nominal.json)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ARROW_NUM_THREADS=1
Rscript benchmarks/run_joint_geuvadis.R "$cache" "$marginal_leads" "$out" "$legacy_lib"
Rscript benchmarks/run_joint_geuvadis.R "$cache" "$marginal_leads" "$out" "$legacy_lib" "$native_lib"
```
