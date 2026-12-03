# Progressive output for genome-wide QTL scans

Plan for review; no implementation changes. This extends the [native refactor
plan](fastqtl-fbm.md) and [nominal performance audit](../../benchmarks/nominal-profile/README.md).

## Requirement and scale

Complete SNP summary statistics across all features cannot be accumulated in
memory for a production genome-wide scan. Native concatenation must assemble
bounded output batches, with progressive file writes. Returning one enormous R
data frame is reserved for explicitly small runs.

Genome-wide cis mapping means applying the supplied cis intervals throughout
the genome. It does not imply testing every genome-wide SNP against every
feature. Both can generate large outputs; this plan retains the current cis
model and user-supplied intervals.

Illustrative sizes below count only the five nominal double columns: beta,
SE, t statistic, p-value and FDR. They exclude identifiers, round, null handling,
container overhead, Arrow conversion, writer buffers and temporary copies.
GB/TB here are decimal units; these are arithmetic examples, not measured data.

| Workload | Result rows | Five double columns alone |
|---|---:|---:|
| 20,000 features × 10,000 cis SNPs on average | 200 million | 8 GB |
| 100,000 features × 20,000 cis SNPs on average | 2 billion | 80 GB |
| Exhaustive illustration: 20,000 features × 10 million SNPs | 200 billion | 8 TB |

The four additional permutation double columns add 32 bytes per row: the first
example becomes 14.4 GB for numeric columns alone. Conditional rounds add more
rows. Compression reduces disk usage by a data-dependent amount; it does not
remove the memory needed to construct an uncompressed table. Progressive writes
solve accumulation in RAM. Optional result retention policies address disk size
and write time when complete statistics are unnecessary.

## Current implementation and gaps

The current file-output path already writes one Parquet file per native batch,
then returns an Arrow Dataset. It does not collect every SNP row in R when
`output_dir` is supplied. The remaining problems are:

- C++ returns one result per gene. R constructs per-gene data frames and binds
  them before writing. Multiple representations can coexist during conversion.
- `fastqtl_batches()` estimates output rows using `block_bytes / 128`; this is
  a heuristic rather than an accounting of native, R and Arrow allocations.
- A single gene can exceed that target: batches split between genes, and the
  first oversized gene is admitted. C++ also retains locus-sized candidate and
  permutation state, beyond the final output columns.
- Without `output_dir`, every batch is retained and bound into one large table.
- A file per small batch can create excessive small files at genome scale.
- The 301-feature benchmark measures a useful integration case, not production
  output scaling. Its writer cost cannot predict genome-wide I/O costs.

Current writes are invoked in R with `arrow::write_parquet()`. Arrow performs
encoding, compression and disk writing in C++. The measured 1.25 sampled seconds
includes these operations and conversion, so moving the invocation into C++
cannot remove that entire cost.

## Recommended architecture

```text
FBMs → native gene loop → finalize one locus → bounded native output columns
     → bounded Arrow table → append Parquet row groups → close/rotate shard
     → release batch memory → continue

R receives: lazy SNP Dataset + compact lead table + run metadata
```

1. **Native assembly.** Construct columns directly, without per-gene R result
   lists or `rbind`. Include identifiers and permutation fields in the same
   builder. Finalize BH within each complete locus, matching current NA and tie
   behavior. Emit deterministic row order within each shard, independent of
   worker completion. Preserve existing in-memory table order for small runs.
2. **Separate output and computation budgets.** Introduce an explicit result
   buffer budget, distinct from regression scratch. Account for candidate
   state, worker slots, identifiers, native buffers, simultaneous R/Arrow
   representations, sorting workspace and writer buffers. Set row limits from
   conservative schema-aware byte estimates, then validate actual peak memory.
   A flush releases the preceding batch before admitting another. Start with
   synchronous writes; if writing is slow, computation waits. Any later async
   queue must have a fixed byte capacity and apply the same backpressure.
3. **Progressive writer.** Initially retain the R Arrow wrapper and return one
   completed table per bounded native call. Append several such batches as row
   groups to an open Parquet file; close and rotate files at a configured target
   row/byte count. File size and in-memory batch size are separate controls.
   A file can contain many row groups without retaining all its rows in RAM.
   R coordinates batches/rounds, rather than formatting genes individually.
4. **Dataset layout.** Separate SNP shards from lead results so Dataset discovery
   cannot combine incompatible schemas. Partition SNP results coarsely by
   chromosome and round, with multiple numbered parts in large partitions.
   Avoid a partition/file for each feature. Include feature IDs in the columns
   and write Parquet statistics so selective queries can skip irrelevant data.
   Supply the schema explicitly, including partition types and empty outputs.
5. **Final R result.** Return the existing lazy Dataset-style SNP result, a
   compact lead table, and metadata/counts. Query by feature, chromosome or
   threshold before collecting into R. Do not call `as.data.frame()` on the
   complete Dataset implicitly. Lead q-values remain a once-per-round
   calculation over the full eligible feature family across chromosome shards;
   they must not be computed independently per output batch. This small table
   also drives conditional round selection.
6. **Publication of files.** Write the active shard under a temporary suffix,
   close its Parquet footer successfully, then rename it on the same filesystem
   to its final `.parquet` name. Discover only finalized files. Propagate write
   errors and clean up the active temporary shard. Earlier finalized files may
   remain after failure, but a failed run must not return a successful complete
   result. Keep the existing fresh-directory rule. This adds no checkpoint,
   resume, lock or manifest workflow.

SNP-result memory should depend on configured buffers and active locus state,
not the cumulative number of emitted rows. Feature/window metadata and the
compact lead table still grow with the number of features; mapped input pages
and Arrow allocator behavior must be included in observed RSS reporting.

## A locus larger than the memory budget

Flushing only between genes does not establish a hard memory bound. Locus-wide
BH, permutation beta fitting and EMP2 need information from the complete locus.
Do not calculate them independently for each SNP chunk.

For ordinary cis loci, complete and finalize a locus within the reserved
per-worker budget, then append its rows to the output builder. Until the spill
path is implemented, reject an oversized locus with a clear required-budget
message instead of silently exceeding the configured limit. This limitation
must be explicit in the first release of the output refactor.

For general large/custom loci, add a disk-backed spill path:

- Process bounded SNP chunks using the same phenotype permutation indices for
  every chunk. Accumulate the global maximum per permutation over all chunks.
  Store observed statistics and per-SNP EMP1 counts progressively in temporary
  locus storage; spill genotype scales/candidate arrays as necessary. Do not
  allocate an SNP-by-permutation matrix.
- Once the complete locus is scanned, fit the existing beta model from the
  locus-wide maxima. Compute exact per-gene BH using an external sort of p-values
  with row identifiers when the p-value array exceeds its reserved budget.
- Read the temporary locus data in bounded chunks to calculate each SNP's beta
  p-value and EMP2 from the finalized shared fit/maxima, merge BH results, and
  write final Parquet rows. Preserve deterministic SNP order with bounded
  external merging as needed. Compute the lead from the full locus.
- Remove temporary locus files after final output is safely closed, or when the
  run fails. Include temporary disk usage and extra passes in the benchmark.

This spill path trades temporary disk and a second pass for bounded RAM. A
separate implementation alternative is recomputing SNP statistics after the
global null fit, but it repeats regression/permutation work and should only be
selected after measuring the compute-versus-I/O tradeoff.

## Control output volume explicitly

Retain full statistics when requested; do not silently discard rows. Preserve
the current `output_dir` and lead-only capabilities, and propose explicit modes:

| Retention | Intended use | Required inference |
|---|---|---|
| All SNP rows to Parquet | Fine mapping and downstream reanalysis | Current full-locus inference |
| User-selected nominal-p threshold | Smaller association catalogue | Test the full locus; filter finalized rows |
| User-selected top K per feature | Compact exploratory output | Test the full locus; preserve shared correction |
| Lead only | Discovery summary | Keep testing all eligible SNPs for lead selection and the locus null |

Compute BH over all tested rows before filtering. Permutation maxima and beta
fits must also include all eligible SNPs, including SNPs whose rows are not
saved. Output filtering is a storage policy and cannot change the testing
family. Record tested versus written counts and the selected policy in the
compact metadata/lead output. Filtering does not imply faster regression.

Before scanning, estimate candidate pair counts from intervals and report an
uncompressed output estimate without inspecting genotype/phenotype values.
For a projected large in-memory result, require the caller to choose a file
destination or explicitly override the memory limit. Do not invent a persistent
destination automatically. Keep in-memory materialization available for small
fixtures and deliberately selected subsets.

## Writer options and implementation sequence

1. Implement native column assembly plus bounded progressive writes through the
   existing Arrow R API. Add shard rotation and explicit memory accounting.
   Preserve the stock bigstatsr kernel, stock FBM accessors and all inference.
2. Implement and validate the oversized-locus spill path before advertising
   arbitrary-window bounded-memory support. Until then enforce the explicit
   per-locus limitation above.
3. If profiles show material conversion costs, evaluate Arrow's C Data Interface
   to pass native-owned buffers to R Arrow without a data-frame conversion.
   Validate string encoding, null representation and buffer ownership; zero-copy
   numeric import does not imply every column or Parquet encoding is zero-copy.
4. Evaluate direct C++ Arrow/Parquet writing only against the completed streaming
   baseline. A native sink could receive batches within the scan and return
   filenames/counts rather than SNP rows to R. It requires compatible Arrow and
   Parquet development libraries and portable build/link discovery; the R
   `arrow` dependency alone is insufficient. Keep the existing writer as a
   portability fallback. Use public APIs rather than private Arrow R symbols.

The main priority is progressive output and bounded memory. Choosing whether R
or C++ invokes the native writer follows measurement, rather than determining
whether streaming is possible.

## Benchmark and acceptance plan

- Retain the tensorQTL 301-feature panel for numerical and integration parity.
  Compare the current implementation, native assembly with the Arrow wrapper,
  and any later C Data Interface/direct C++ writer separately. Fix codec,
  dictionary policy, schema, row-group sizes and thread settings for comparisons.
- Add controlled streaming workloads with increasing features/pairs, including
  20,000-feature-scale cis output. Repeated fixture outputs may be used for
  writer-only scaling, clearly labelled as synthetic and potentially unusually
  compressible. Use independent realistic columns and identifiers too. Do not
  present writer-only timings as full QTL scan timings.
- Measure regression, locus finalization/BH, assembly, Arrow conversion,
  compression/write and close time separately, plus end-to-end wall/CPU time.
  Record peak RSS, native/writer memory estimates, temporary and final disk
  bytes, file count, row-group sizes and selective feature-query performance.
- Increase total output while holding the buffer and concurrency settings fixed.
  SNP-output memory must plateau within the declared budget/accounting, allowing
  for separately measured feature metadata, leads and input mapping residency.
  Record Arrow allocator retention rather than assuming flushed RSS disappears.
- Test slow sinks and write failures: no unbounded queue, no successful result
  on failure, and no truncated final `.parquet` shard. Test one locus exceeding
  the budget, both the explicit rejection and later external-memory path.
- Verify exact tested/written row counts, gene/SNP identity, types, NA handling,
  empty loci, lead-only output, batch boundaries, chromosome/round partitions,
  and deterministic results across workers. Compare all statistics, BH and
  permutation fields with current output; shared seeds must retain the current
  permutation results. Streamed and small in-memory outputs must agree.
- Verify filtered and full-output modes have identical lead statistics, full-locus
  corrections, and conditional gene selection. Check q-values across the whole
  round, not separately within chromosome partitions. Opening the Dataset must
  not collect the complete SNP table into R.
- Use one warm-up and five sequential timed repeats for feasible performance
  cells, randomize method order, and report ranges. For expensive production-scale
  runs, record fewer repetitions explicitly and publish the resource limits.

This document defines proposed work. No new output mode, memory guarantee,
retention option, spill path or writer is implemented by this amendment.
