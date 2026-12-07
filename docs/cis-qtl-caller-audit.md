# cis-QTL caller audit and API proposal

This audit covers the exported analysis entry points and their repository
callers in tests, benchmarks, examples and vignettes. The proposed API changes
below are for review. The branch implements the torch dispatch and output
corrections.

## Current callers

| Caller | Responsibility and expected behavior | What can confuse users |
| --- | --- | --- |
| `run_conditional_qtl()` | Shared dispatcher for native, legacy and torch scans on a prepared design. On torch, the implicit mode is independent if conditioning is enabled and nominal otherwise. An explicit permutation or interaction mode selects its own workflow when conditioning flags are omitted. | The name suggests a conditional-only routine. The public flags and backend option lists both express analysis choices. For native scans, `fastqtl_args` can override inherited settings, including conditioning controls and input arguments. |
| `marginalQTL()` | No genotype conditioning. Native and legacy calls use the existing marginal path. Torch accepts nominal, permutation and interaction. Omitted preprocessing now matches the direct dispatcher for each torch mode. Explicit preprocessing takes precedence. | Marginal refers to a model without SNP conditioning. Nominal is a p-value calculation within that model, and permutation is a separate inference choice. Native advanced overrides can circumvent the wrapper's intended contract. |
| `bigQTL()` | Convenience wrapper that computes phenotype and genotype PCs, then calls `run_conditional_qtl()`. Set both PC counts to zero for a prepared design. | The package name and function name are the same, which makes the function look like the canonical entry point. Its five-plus-five PC defaults change the fitted model. The same PC controls also exist on `fastqtl_cis()`. Combining the two can apply PC preparation twice. |
| `fastqtl_cis()` | Advanced native engine interface. Owns threading, tiling, output, optional PCs, permutation and conditional settings. Native engine benchmarks use it directly. | The name can suggest a call to the upstream executable. It uses bigQTL's native implementation. Its `nominal` result can include stepwise rows and its `mode` covers inference while conditioning has separate flags. |
| `test_snps_with_indices()` | Low-level legacy regression for known SNP indices and a prepared response or design. Internal legacy forward and backward routines use it. | It is exported alongside whole-scan functions even though it doesn't perform window selection or manage a scan. |
| Preparation and correction helpers | `bigPheno()`, the PC helpers and `rint()` prepare data. The index and covariate helpers support the legacy regression path. The eigenMT helpers implement separate multiple-testing corrections. | These functions are used before or after a scan. They can be documented together by task without changing how they are called. |

The torch benchmarks now read the explicit torch table fields. The native
benchmark still reads the native wrapper's existing `stepwise` result.
Native and legacy callers retain their current result schemas and layouts.
The legacy dispatcher expects a disk destination, while the native and torch
paths support in-memory results. The legacy native-style stage controls and
torch independent discovery also apply different selection rules.

## Corrected on this branch

- An unspecified torch permutation or interaction scan uses the supplied
  phenotype scale and a one-variant window minimum through either dispatcher
  or marginal wrapper. Explicitly configured preprocessing remains effective.
- The marginal wrapper diagnoses torch independent mode. The shared
  dispatcher rejects explicit flags that disable a required phase of torch
  independent mapping. That workflow always uses permutations.
- Torch emits `marginal`, `stepwise` and `allbutone` tables by stage.
  Interaction terms have an `interaction` table. The `analysis` column in
  each table and in the independent trace identifies the stage. Each disk
  table has a matching directory field. Requested empty tables stay readable.
  Summary-only runs publish their summary files and omit per-variant paths.
- Saved discovery continues to supply the original global cutoff and leads.
  A run that requests variant rows regenerates the observed marginal table
  for the supplied discovery family without rerunning marginal permutations.
  Conditioning can still be restricted to the requested `subset`.

## Proposed structure for review

1. **One standard scan entry point.** Introduce a name such as
   `run_cis_qtl()` and keep the existing functions as compatibility
   wrappers. The standard call would take bigPheno, bigSNP, coordinates and a
   prepared sample-keyed design. Its explicit analysis choice could be
   `mode = "nominal" | "permutation" | "independent" | "interaction"`, with
   one documented default per mode. Prefer a separate engine argument and
   keep CPU, CUDA and MPS as execution targets.
2. **Make preprocessing visible.** Keep `bigQTL()` as a convenience for
   users who want automatic PCs. Show a separate preparation path for users
   with a supplied design. In a future standard entry point, one layer
   should own PC preparation and one layer should resolve RINT and the
   minimum window size. The advanced backend options should accept backend
   controls and leave inputs and workflow selection to the public call.
3. **Expose differences in conditional inference.** Document native
   nominal-threshold conditioning and torch discovery-based independent
   selection side by side. If the standard entry point exposes both, give
   the selection rule an explicit name. Its support table should show which
   engines implement each analysis and which permit fixed permutations,
   gene-specific thresholds and saved discovery.
4. **Use one named result contract across engines.** Start from the torch
   stage labels introduced here. Define how requested empty tables, absent
   phases, summary-only output and disk paths behave. Treat the native
   `stepwise` field that currently includes marginal rows as a compatibility
   contract and provide a migration path before changing it. Keep lead and
   trace summaries separate from per-variant scan tables.
5. **Keep advanced interfaces accessible.** Describe `fastqtl_cis()` as the
   advanced native interface and the index-based regression as an advanced
   helper. Review whether either needs a clearer alias after the standard
   interface is agreed.

The decisions to review are the standard function name, its default analysis,
whether both conditional selection rules belong in that function, and the
compatibility policy for combining marginal and forward rows in native output.
