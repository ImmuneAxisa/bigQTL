# Porting tensorQTL cis mapping to bigQTL with R torch

## Public contract

Add `engine = "torch"` to bigQTL's public dispatch and pass it through the high-level wrapper. Accept the existing bigSNP, bigPheno, phenotype coordinates and sample-keyed design. Use the existing Arrow writers and R result conventions. Make torch an optional runtime dependency. Keep the existing engines available to callers. Expose device selection independently of the statistical method. Record the resolved engine, device, numeric precision, selection method and cutoff in results.

For the new independent-signal workflow the default is the ungrouped tensorQTL v1.0.10 discovery and conditioning procedure. Existing calls requesting legacy nominal stepwise analysis retain their interpretation. Distinguish the requested analysis from its execution engine in dispatch. In particular, prevent the existing wrapper defaults for RINT, minimum SNP count, nominal significance and five forward steps from silently altering a tensorQTL reference analysis. Resolve preprocessing once before engine dispatch and record it.

## Selection rules

1. **Discovery default.** Compute an unconditioned cis permutation result per eligible phenotype. Estimate Storey q-values from discovery beta p-values over the complete declared discovery family. Default FDR is 0.05. Among phenotypes with q-value at or below FDR, take the largest discovery beta p-value. Freeze this single cutoff before scheduling conditional jobs. Seed each passing gene with its discovery winner. Support conditioning a subset of a completed discovery run by carrying its original cutoff and lead records into the subset. A shard cannot estimate its own global cutoff. Record the tested family, q-value settings and eligible genes. An empty discovery set should return an explicitly empty result.
2. **Manual gene-specific option.** Proposed argument `gene_thresholds` is a table keyed by `pheno_name` with a numeric `threshold` in (0, 1]. Its rows specify exactly which loci enter the analysis. Validate unique known IDs and finite cutoffs before running scans. Use the existing phenotype-coordinate mapping for each locus. With this table, bypass the cohort q-value gate. Compute the marginal lead for each listed gene and admit it when its p-value passes that gene's cutoff. Use that same cutoff for every subsequent forward and backward test for the gene. Preselection alone does not force the marginal SNP into the model. Record a marginal failure so users can distinguish a tested locus from one absent from the table.
3. **Manual p-value scale.** Default to `selection_p = "beta"`. Allow empirical permutation or nominal thresholds as explicit alternatives. A table uses one declared scale across its rows. Empirical selection compares the observed best statistic with window-wide permutation maxima using the plus-one correction. Flag cutoffs below the attainable minimum 1/(B+1). Include the p-value scale in persisted results. The default discovery procedure always uses the upstream beta scale.
4. **Forward search.** Append each accepted dosage to the base covariates, rescan the entire eligible window, recompute degrees of freedom and the conditional null, and compare the winning p-value to the cutoff using inclusive comparison. Reuse permutation orders across fits. Retain forward order and tie policy. Stop on failure. Detect exhausted degrees of freedom or repeated winners and expose a diagnostic. Label any user-requested truncation distinctly.
5. **Backward search.** For each forward lead, condition on all the other original forward leads and rescan the window. Keep a passing winner once per phenotype in forward-rank order. A different SNP may represent the signal. Each rescan uses the original forward set. Retain a singleton directly as upstream does. Preserve the existing all-but-one scan output and add a compact independent result with omitted forward ID, final winner, original rank, conditioning IDs, observed p-value and cutoff.

Both packages already rescan all-but-one models. The existing native workflow admits forward leads with a nominal cutoff and optional step cap. Conditional permutation statistics alone do not reproduce the discovery gate or backward retention rule. Reuse the scan and result concepts. Implement the decision rules once in the controller.

## Port boundaries

| Upstream component | R implementation responsibility | Scope |
|---|---|---|
| core.py residualization, normalization, correlation, allele statistics | R torch for batched linear algebra. R stats for scalar distributions and checked tail probabilities. | Essential for all scans |
| genotypeio cis generator and sample indexing | Adapt bigQTL's existing sample intersection, interval index and bounded FBM reads. | Essential input semantics |
| cis.py nominal and permutation scans | One shared block kernel, with nominal output or a streaming reducer for maxima. | Essential |
| core.py beta fitting and post.py q-values | Match upstream effective-df estimation, beta likelihood, parameterization and qvalue settings using R. Test any existing bigQTL implementation against intermediate values before reuse. | Essential for default discovery |
| cis.py map_independent | Host-side sequencing over the same conditioned scan and permutation reducer. | Essential |
| interaction nominal regression | Dedicated batched small regression with main effects and product terms. | Separate planned capability |
| CLI, PLINK readers, pandas tables and file naming | Existing bigQTL objects and writers supply the public interface. Python reads prepared data only in the reference benchmark. | Reference tooling |
| Grouped phenotypes, trans scans, fine mapping, plotting | Separate scientific or downstream workflows with additional contracts. | Deferred |
| eigenMT and other post-processing | Reuse existing bigQTL routines if an interaction output needs this adjustment. Validate separately from regression coefficients. | Optional reporting |

## Implementation sequence and stopping points

### 0. Freeze the reference

Pin the v1.0.10 tag to its resolved commit in the benchmark manifest, and record Python, PyTorch, SciPy, qvalue, R torch and libtorch versions. Extend the existing GEUVADIS harness using its checksummed inputs and sample order. Its small chr18 profile has 445 samples, eight phenotypes and 26 covariates. Use smoke for frequent regressions and full for discovery and conditional comparisons. Record discovery family membership explicitly. A smoke subset can give a different cutoff from the full run.

Export tiny deterministic fixtures through the release functions. Capture allele counts, residual correlations, slopes, errors, permutation maxima, beta parameters, effective degrees of freedom, q-values and selected leads. Store explicit sample permutations and convert Python zero-based indices to R one-based indices exactly once. Use ordinary R linear models as an independent numerical check. Stop when a reference-only run regenerates the fixtures and reproduces the prepared GEUVADIS input identities.

### 1. Develop two components in parallel

**FBM adapter.** Start from the index preparation in R/fastqtl.R. Gather aligned sample rows and contiguous or indexed variant blocks. Convert the samples-by-variants FBM slice into the variants-by-samples tensor expected by the kernel. Preserve original variant order for ties. Verify inclusive interval boundaries, reordered samples, dosage allele and decoded missing values. For tensorQTL parity, mean-impute missing dosages on aligned samples before filtering. Keep counts and filters on the same samples as the release. Test a coded FBM, continuous ALT dosage and an entirely missing or monomorphic variant.

**Dense CPU kernel.** Center inputs, build the covariate projection once per design, residualize genotype and phenotype and compute normalized dot products. Recover slopes and standard errors on the residualized scales and compute two-sided t tails with the model's residual degrees of freedom. Match the reference intercept and covariate conventions. Exercise no covariates, reordered columns, a dosage reversal and a near-collinear design. Document rank-deficient handling separately. A dose reversal should reverse the slope and preserve its two-sided significance.

Integrate these tracks through one internal conditioned scan contract accepting sample indices, cis variant blocks, base design, conditioning dosages and an output consumer. Stop when a public R call emits nominal GEUVADIS rows and agrees with the CPU reference on tested pairs and signed effects.

### 2. Add permutation discovery

Match the order in which the release permutes, residualizes and normalizes. Provide fixed permutations for validation and seeded generation for normal calls. For every permutation retain the maximum squared correlation across the whole cis window. Merge maxima across variant tiles before deriving empirical or beta p-values. Stream permutation batches and keep only the maxima needed for fitting. Compute the observed winner, allele summaries and effect direction from the original aligned data.

Fit beta parameters in host double precision and compare the intermediate transformed probabilities, effective df and beta shapes with SciPy reference values. Exercise a tied maximum, finite permutation floor, extreme tail and degenerate null. Surface failed fits with locus identifiers. Never silently substitute empirical p-values in a beta selection decision. Stop when changing tile sizes preserves winners, maxima and discovery calls on fixed permutations.

### 3. Add independent mapping and manual loci

Implement the rules above as a controller over the validated scan. Compare full discovery input, passing gene IDs, numeric cutoff, each forward inclusion and backward replacement against Python. Include constructed loci with zero, one and two signals, a replacement winner, a duplicate backward winner and a borderline cutoff. Test two genes sharing the same observed p-value but having different manual thresholds. Test a preselected nonsignificant gene, overlapping windows, a manual run containing one locus, and a subset drawn from an earlier global discovery run. Stop when the public entry point produces traceable independent calls and GEUVADIS discrepancies can be attributed to a specific decision.

### 4. Add cis interactions in parallel with steps 2 and 3

Branch from the nominal CPU scan. Take a sample-keyed exposure vector or matrix aligned alongside the design. Construct products from raw dosage and exposure, then center and covariate-residualize the main and product terms as upstream does. Fit genotype, all exposure main effects and their genotype products jointly per variant. Return coefficient, standard error and p-value with explicit term labels. For k exposures the full-rank model consumes 2k additional degrees of freedom beyond the additive model. Match the pinned release's interaction-specific allele-frequency filtering and top-hit definition for each supported mode.

Begin with one continuous exposure and one binary exposure as separate fixtures. Check individual coefficients against R lm and the upstream interaction kernel. Then add multiple exposures with correlated main effects and test singular genotype-by-exposure designs. Tile by variants because product tensors grow with exposure count. Test the public interaction call independently of conditional discovery. Stop first at verified single-exposure nominal interaction results and again at verified multi-exposure results. Conditional discovery of interaction effects would require a separately defined null and selection rule.

### 5. Verify CUDA and Apple Silicon MPS

Begin device smoke tests once the nominal CPU kernel works. Share the tensor implementation across devices. Probe the R torch version and operators on real hardware, including reductions, indexing and batched linear solves. Keep beta fits, q-values and high-precision probability tails on CPU. Record any operation intentionally dispatched to CPU. Compare each accelerator with the CPU reference after nominal, permutation and interaction integration.

Target machines with 64 GB host or unified RAM. Budget device memory separately on CUDA. On MPS include R, FBM pages, tensor copies and device buffers in the same machine budget. Estimate live bytes from samples S, variants V, permutation batch B and exposure count K. Include the V by S genotype and residual buffers, B by S permutations, V by B correlation tile, V by S by K interaction products and output buffers. Bound both V and B, reserve headroom for the allocator and solver workspace, and serialize jobs per device initially. Stream Arrow batches. On allocation failure shrink a tile and retry before committing that tile's output. Stop after a real-device run on each platform reports wall time, peak memory, chosen batch sizes, software versions and reference agreement.

## Acceptance and release order

Use exact comparisons for aligned IDs, tested pairs, fixed permutation indices, filter decisions, well-separated lead IDs, conditioned sets and independent ranks. Compare effect estimates and standard errors with combined absolute and relative tolerances. Compare tiny probabilities in log space and inspect both sides of selection boundaries. Establish field-specific tolerances from the pinned CPU fixture before evaluating accelerator output. Include exact ties and near ties as named cases. Investigate discontinuous changes in calls individually. Report cold start and steady-state timing, peak RSS and device memory separately. The existing full GEUVADIS profile and synthetic multi-signal cases complement each other.

Land reference fixtures first. The reader and CPU kernel can then proceed independently. Release nominal scanning as the first usable increment. From there, interaction fitting, permutation calibration and accelerator testing can proceed in parallel. Merge independent mapping only after permutation parity and global threshold aggregation are verified. Final acceptance requires the full public object-to-result path on CPU, CUDA and MPS, optional installation without torch, regression coverage of existing calls, and a 64 GB memory report. Record measurements only after execution.

## Source anchors

- [bigQTL public conditioning wrapper](https://github.com/ImmuneAxisa/bigQTL/blob/plan/fastqtl-fbm/R/bigQTL.R)
- [FBM scan and output contract](https://github.com/ImmuneAxisa/bigQTL/blob/plan/fastqtl-fbm/R/fastqtl.R)
- [GEUVADIS preparation and profiles](https://github.com/ImmuneAxisa/bigQTL/blob/plan/fastqtl-fbm/benchmarks/README.md)
- [Release cis and independent mapping](https://github.com/broadinstitute/tensorqtl/blob/v1.0.10/tensorqtl/cis.py)
- [Release regression and probability kernels](https://github.com/broadinstitute/tensorqtl/blob/v1.0.10/tensorqtl/core.py)
- [Release discovery q-values](https://github.com/broadinstitute/tensorqtl/blob/v1.0.10/tensorqtl/post.py)
