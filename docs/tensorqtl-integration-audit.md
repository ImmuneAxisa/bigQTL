# bigQTL torch integration audit

Audited `plan/tensorqtl-r-torch` at `397471b`, including the original
tensorQTL port, stage-labeled Parquet output, and paired covariates in all
four torch scan modes. The full CPU suite passes. The new
[paired response vignette](../vignettes/torch-paired-cis-qtl.Rmd) runs
end to end on CPU. Three confirmed issues affect degenerate models or
discovery reuse. CUDA and Apple MPS verification remain open.

## Confirmed findings

### High · Saved discovery can accept edited genotype or response data

The paired FBM signature streams a content hash and includes the row and
column mappings. Genotype and response use path, size, modification time
and dimensions. Memory-mapped writes can leave those properties unchanged.

In the 48-sample paired test fixture, the public independent call accepted
saved discovery after changing the first value of the response FBM in
place. The gene A beta p-value stayed at 0.0432163 in the reused discovery.
A fresh scan gave 0.814449. A separate edit to a genotype dosage left the
same metadata unchanged and also preserved the stale discovery; the fresh
gene B beta p-value changed from 0.00340919 to 0.00124920. Subsequent
conditional fits can therefore use the edited inputs with leads and a
cutoff calculated from the earlier inputs.

Use a content fingerprint or an explicitly immutable input snapshot for
genotype and response provenance before accepting reuse. Include tests
that modify existing FBMs in place without relying on timestamp updates.
Until then, keep genotype and response FBMs unchanged between discovery
and reuse, or recompute discovery after editing them.
[Discovery signature](../R/torch_inference.R#L48)

### High · Interaction-product aliasing survives the paired genotype guard

The paired guard screens a SNP whose **dosage** lies in the adjustment
span. The interaction kernel then builds a joint design with exposure
main effects and dosage-by-exposure products. A product can be collinear
with the adjustment design even when the dosage is estimable. The
normal-equation inverse checks the solver status and finiteness. Roundoff
can make an exactly singular model pass both checks.

I supplied `v1 * exposure` as the paired covariate and scanned an
interaction model containing the same product. The public table reported
a finite coefficient for that unidentifiable term in both precisions.
The estimate was approximately `-1.10e6` in float32 and `-1.42e14` in
float64. This is directly relevant when testing whether a candidate
interaction adds signal after a known SNP-by-exposure effect.

Check estimability of the projected joint design before inversion and
define the result status for a singular variant. Add a case where an
interaction product equals an adjustment column and a nearby estimable
control. When the current workflow adjusts for a known interaction
product, exclude the corresponding SNP and exact dosage proxies from
the candidates.
[Paired genotype gate](../R/torch_interaction.R#L111) ·
[Joint design and inverse](../R/torch_interaction.R#L51)

### High · The additive estimability guard depends on how equivalent covariates were supplied

The guard introduced with paired covariates correctly handled a lead
dosage in the scan window. It runs only for phenotypes with a matched
paired column. A shared-only design still treats any positive residual
variance as estimable.

The original 64-sample alias probe still yields beta approximately 1
and p approximately `1.04e-203` when genotype, phenotype and a shared
covariate are equal. Supplying the same adjustment via the paired object
instead gives unavailable beta and p for both variants because the
phenotype is entirely explained by the covariate. An equivalent model
should make the same estimability decision regardless of the input
route. The existing failure mode also affects exact LD proxies in
unpaired independent searches.

Apply one scale-aware estimability rule to nominal, permutation and
conditional models. Include the same aliased synthetic case through
both entry paths and a test for a perfect-LD proxy after adding a
selected dosage.
[Additive validity](../R/torch_core.R#L122) ·
[Paired-only QR](../R/torch_input.R#L86) ·
[Permutation eligibility](../R/torch_permutation.R#L138)

### Medium · Some benchmark pass flags and public contracts still differ

The nominal comparator calculates errors only where both values are
finite, so it can miss finite-versus-infinite mismatches. The discovery
gate uses set differences for final calls, which can hide duplicate
gene/rank/variant keys. It reports empirical, q-value and nominal
p-value deviations while applying hard gates to fewer fields. The
nominal and interaction Python benchmarks exercise the stock kernels
through a benchmark driver. The independent stock comparison applies to
shared-covariate fits, since `map_independent()` in tensorQTL v1.0.10
has no paired argument. Paired independent coverage instead checks the
public path against per-phenotype fits that explicitly include the
paired column in the design.

The torch stage names are explicit. Native and legacy continue to
expose their established result shapes, including native combined
marginal and forward rows under `stepwise`. The current caller audit
describes the candidate standard entry point and migration choices.
[Nominal gate](../benchmarks/tensorqtl/compare_nominal.R#L70) ·
[Discovery gate](../benchmarks/tensorqtl/compare_discovery.R#L125) ·
[Caller audit](cis-qtl-caller-audit.md)

## Handoff review

| Implementation chunk | Current integration |
| --- | --- |
| 1 · Upstream oracle | The pinned v1.0.10 fixtures still cover signed terms, fixed permutations and a real backward lead replacement. GEUVADIS reports cover nominal, discovery and interactions. Stock paired interaction statistics were compared at the pair level because the upstream top-hit writer errors after generating those rows. |
| 2 · FBM alignment | Genotype, phenotype, shared design, exposure and paired adjustment have explicit sample alignment. Paired columns are matched by phenotype ID and are read one vector at a time. Tests reverse both sample and phenotype storage order and leave one phenotype without a paired column. |
| 3 · Additive CPU kernel | The regression and residualization handoff passes the float32 oracle and double-precision regression tests. Shared-only aliasing remains a release blocker. |
| 4 · Public dispatch and datasets | The previous marginal/direct preprocessing mismatch is corrected for torch permutation and interaction modes. Nominal, interaction, forward and backward paths publish explicitly labeled Arrow datasets. Empty requested tables round-trip with their schemas. Summary-only paths emit summary files. |
| 5 · Permutation null | The shuffle-before-projection rule also applies with a paired baseline and with selected dosage covariates. Fixed sample-index permutations, maxima reducers, replay and tile shrinkage have CPU coverage. |
| 6 · Calibration and discovery | Paired fits account for their additional model degree of freedom. The cohort cutoff stays global in a subset run. Paired content changes invalidate the signature. Genotype and response in-place edits can still evade reuse validation. |
| 7 · Forward and backward selection | The paired baseline is present at the marginal seed, each forward step and each backward fit. A synthetic two-signal example matches fitting each gene separately with its baseline appended manually. The all-but-one controller still conditions on the immutable forward set. |
| 8 · Interactions | A single table reports SNP, exposure and product terms. Paired adjustment and the residual degrees of freedom agree with stock pair-level fits. Joint-product rank needs an explicit check. |
| 9 · Devices and bounded scratch | CPU tests cover tile budgets and allocation replay. Paired validation adds a streamed fingerprint before reuse and a per-phenotype covariate vector. Real CUDA, Apple MPS and a 64 GB target-machine memory profile remain unverified. |
| 10 · Release and examples | The GPU fidelity vignettes remain runnable. The new paired vignette covers response scans, saved discovery, independent mapping, manual thresholds, Parquet output and an adjusted multi-exposure scan. |

## Validation and release priorities

The full CPU suite completed with four accelerator tests skipped. A live
knit of the new vignette verified both simulated independent SNPs, wrote and
opened the three Parquet stages, and ran the adjusted interaction fit.
Fresh CPU comparisons against pinned stock references passed for 61,550
nominal pairs and 520,765 interaction terms. The interaction panels matched
23 of 24 lead IDs exactly, with one dosage-equivalent pair. The
301-phenotype discovery smoke run at 100 kb and 32 permutations matched
221 discoveries and all 422 independent calls. These reference comparisons
use the shared design. Paired conditioning was verified independently
against explicitly adjusted single-phenotype runs.

Before release, prioritize stale-discovery prevention and one
estimability policy across additive and interaction paths. Then tighten
the benchmark pass gates and run the device-specific acceptance tests.
For routine paired analyses on well-conditioned CPU inputs, the tests and
the runnable vignette exercise the complete public path.
