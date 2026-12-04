# Progressive output for genome-wide cis scans

A scan with 20,000 phenotypes and 10,000 variants per cis window produces
200 million rows. The four nominal double columns alone occupy 6.4 GB
uncompressed. Permutation mode adds four more double columns. Identifiers,
round, container overhead and temporary buffers add to those totals.

## Scan and output flow

C++ completes each locus before emitting its SNP statistics. The locus-wide
permutation maxima, beta fit, lead selection and SNP p-values therefore
use the full cis interval, including when its rows span several output batches.
The main R thread imports the native columns through the Arrow C Data
Interface and writes each finished batch synchronously. The backend uses
the existing R Arrow dependency.

`output_rows` defaults to 1,000,000 and caps rows per output batch, including
when a single locus is larger. Each nonempty file-backed batch creates a
Parquet part in

```text
<output_dir>/fastqtl/<analysis>/chromosome=<URL-encoded chromosome>/round=<round>/part-*.parquet
<output_dir>/fastqtl/lead.parquet
```

The analysis directory is `nominal` for a marginal scan or `stepwise` and
`allbutone` for conditional analyses. The writer publishes each part after completing its Parquet write. A failed
write aborts the scan and removes its temporary file. Earlier completed files
can remain in the output directory. Successful scans return a lazy Arrow
Dataset when there are SNP rows, plus the compact lead table and metadata.
Chromosome and round can be used to select partitions before collecting
results. Sort collected rows explicitly when their order matters.

The nominal schema includes phenotype ID, chromosome, SNP ID, effect, standard
error, t statistic, p-value and round. Permutation mode adds residual Pearson
correlation, EMP1, the beta-adjusted p-value and EMP2. Lead Storey q-values use
the eligible phenotype family across chromosomes for each round.
Conditional selection uses the nominal p-value threshold.

With `output_dir = NULL`, the scan retains the SNP results for an in-memory
data frame. With `return_nominal = FALSE`, it returns a lead summary without
emitting SNP batches.

## Memory and file sizes

The row threshold limits each emitted output batch. Peak memory also depends
on active locus state, computation scratch, sample and feature metadata, lead
results, mapped FBM pages, string sizes and Arrow and Parquet buffers. A large
custom interval can still require substantial computation memory. Small row
thresholds produce more Parquet parts.

Benchmark end-to-end wall time, peak RSS, total output bytes and part counts
alongside parity checks. Compare equivalent schemas and record the row
threshold, worker settings and workload for each run. The
[301-feature nominal profiling panel](../../benchmarks/nominal-profile/README.md)
provides a historical baseline for the native scan pipeline.
