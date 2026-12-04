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

Both engines used the same design with one analysis worker and single-threaded BLAS. Each invocation ran in a fresh R process. The elapsed time includes RINT, the marginal and conditional scans, and writing and opening the Parquet datasets. An untimed warmup per engine preceded three sequential timed runs per engine, with engine order randomized within each repeat. Input parsing and file-backed matrix setup were timed separately. The legacy output includes per-scan BH-adjusted p values, so the timings compare the full workflows and their respective output schemas.

## Reproduce

Run from the package root with the archived legacy and native builds available. The marginal lead file comes from the native nominal stage of the existing Arrow output benchmark. The cache's dosage file is mapped read-only.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ARROW_NUM_THREADS=1
Rscript benchmarks/run_joint_geuvadis.R "$cache" "$marginal_leads" "$out" "$legacy_lib"
Rscript benchmarks/run_joint_geuvadis.R "$cache" "$marginal_leads" "$out" "$legacy_lib" "$native_lib"
```
