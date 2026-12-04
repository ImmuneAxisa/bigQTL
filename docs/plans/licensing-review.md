# Licensing review of the native cis-QTL refactor

Reviewed 4 December 2026 against branch `plan/fastqtl-fbm`, base commit
`992702d`, the current native sources and the reference versions below.
This is a technical assessment of distribution requirements, not a legal opinion.
Following maintainer authorization, this revision adopts GPL version 3 for the
current bigQTL software and first-party documentation. `DESCRIPTION` now declares
`GPL-3`; `COPYING` contains the full license, and `inst/COPYRIGHTS` plus
`inst/licenses/` retain third-party notices. The C++ sources explicitly identify
bigstatsr/rmio, FastQTL and Arrow provenance. Prior license grants are not revoked.

## Adopted license

The combined native bigQTL software is distributed under **GPL version 3**,
with the required upstream notices and corresponding source. The former
`License: CC BY 4.0` declaration alone did not describe the terms governing
the compiled GPL code in this refactor. The maintainer has authorized the
GPL-3 change; no separate CC BY exception is being applied to the current
first-party documentation. Earlier CC BY grants remain effective.

This decision does not depend on proving whether the FastQTL-compatible
beta routine is a copyright adaptation: the native regression path already
instantiates GPL-3 bigstatsr templates inside bigQTL's shared library.

## What is actually used

| Component | Evidence in this checkout | Relevant terms and consequence |
|---|---|---|
| FastQTL reference | `francois-a/fastqtl` commit `3af620bac046b6e4ec06e26c95c7135e6d415c80`; used for source inspection and optional CLI comparisons | `LICENCE` contains GPLv3; the source-file notices grant GPL-3-or-later. Preserve those upstream terms for any adapted code. |
| Native permutation/beta implementation | `src/permutation_stats.h`, permutation paths in `src/scan.cpp` | Source-informed reimplementation of the reference algorithm, including effective-DF learning, beta moments/MLE and optimizer settings. It is not a clean-room implementation. See the provenance qualification below. |
| Native regression and FBM access | `src/scan.cpp` includes `bigstatsr/univLinReg.hpp` and `bigstatsr/BMCodeAcc.h`, and instantiates `bigstatsr::univLinReg5` | bigstatsr 1.6.2 declares **GPL-3**. Nontrivial template bodies are compiled into bigQTL, even though no upstream `.cpp` file was copied into the repository. Treat the combined distributed binary as GPLv3-covered. |
| Memory mapping | `LinkingTo: rmio`, through bigstatsr's FBM headers | rmio 0.4.0 declares **GPL-3**; its `COPYRIGHTS` also identifies the MIT-licensed mio component. Retain the applicable notices when distributing covered material. |
| Rcpp / RcppArmadillo | `LinkingTo` and native includes | The Rcpp bridge packages declare GPL-2-or-later, which permits GPLv3 use. Armadillo itself has separate Apache-2.0 terms in current releases. |
| bigsnpr | Existing R import | bigsnpr 1.12.21 declares GPL-3. This was an existing dependency; the compiled bigstatsr templates provide the concrete additional distribution issue in this refactor. |
| Arrow | R import and C Data Interface ABI | Arrow 25.0.1 declares Apache-2.0. There is no direct libarrow C++ link in this implementation. Preserve applicable Apache notices for any copied material; the ABI avoids a C++ linking dependency, not license obligations. |
| Original bigQTL material | `DESCRIPTION`, `LICENSE.md`, `COPYING` | Current software and first-party documentation: GPL-3. Prior CC BY 4.0 grants remain effective. Third-party terms are retained, not replaced. |

Version/license declarations above were checked in the installed packages'
`DESCRIPTION` files, bigstatsr's installed headers, and rmio's `COPYRIGHTS`.
The upstream source links below allow these findings to be checked independently.

## FastQTL: method, code and executable are different uses

Implementing the published mathematical method does not, by itself, require
copying its software license. Matching numerical results, permutation definitions
or a beta distribution also does not by itself establish code derivation.
Copyright in implementation expression is a separate question.

Here, upstream source was inspected to match implementation details. The current
native files do not vendor FastQTL source files or link FastQTL/GSL, and the
beta fit uses a custom C++ simplex optimizer and R math functions instead of
FastQTL's GSL calls. Nevertheless, different names, structure and lack of a
whole-file copy do **not** prove that code is independent for copyright purposes.
The closest areas to review are `fit_permutation_beta()` and `minimize()` against
FastQTL's `analysisPermutation.cpp`, `df.cpp` and `mle.cpp`.

The conservative distribution approach is to acknowledge this provenance,
retain the applicable FastQTL authorship/license notices for adapted portions,
and use GPLv3 for the combined software. Do not claim a clean-room exception
based on this inspection. This review is not an exhaustive similarity or
copyright-ownership determination.

The reference executable is a separate case. Production `fastqtl_cis()` does
not invoke it and does not require FastQTL to be installed. Tests and benchmark
scripts optionally execute it as a separate process, exchanging ordinary files.
Using that CLI as a comparison tool does not alone make the caller GPL-covered.
The GPL issue here is the code incorporated into the native library and any
adapted implementation, not the name of the engine or the benchmark invocation.

## What distribution requires

For distribution of a GPLv3-covered combined work, the practical requirements
include retaining applicable copyright/license notices, identifying modifications,
supplying the GPLv3 text, and providing the corresponding source under GPLv3.
Source must include the covered implementation and relevant build scripts;
binary releases need a GPLv3 section 6 compliant source-delivery mechanism.
For dependencies incorporated into the binary, preserve the exact source
versions and their notices as part of that release process. Merely providing
an executable hash or a general upstream homepage is not a substitute for
the applicable corresponding-source obligation.

GPLv3 permits commercial use. It does not impose a fee, prohibit industry
research, or automatically license phenotype data, numerical association
tables or plots under GPL. Private use/modification normally does not require
publishing source. Ordinary GPL, unlike AGPL, has no general requirement to
publish source simply because users access a service over a network.
Distribution to recipients is the relevant trigger here; it does not always
require publishing the entire research pipeline to the public internet.

Benchmark scripts download FastQTL, bgzip/tabix and PLINK outside the package;
they do not ship those executables in the R source archive. Downloading and
running the official programs locally differs from redistributing their
binaries in an R package, Docker image or downloadable benchmark bundle.
If such a bundle is distributed, include each component's applicable notices
and arrange matching source availability. FastQTL's static binary can also
contain third-party components; the top-level GPL text is not a complete
inventory of those dependencies. Tabix has its own MIT notices, and PLINK's
applicable release licenses must be retained separately.

## Implemented licensing and release requirements

1. The maintainer authorized GPL-3 for the current package. Prior CC BY 4.0
   grants remain effective; this release does not revoke rights already
   granted to recipients of older material.
2. `DESCRIPTION` declares `License: GPL-3`. The full GPLv3 text is in root
   `COPYING` and `inst/COPYING`, so it is included in source and installed
   packages. `LICENSE.md` explains scope and retained third-party terms.
3. `src/scan.cpp` identifies the compiled bigstatsr/rmio contributions and
   FastQTL permutation provenance; `src/permutation_stats.h` identifies the
   source-informed beta/DF adaptations, original authors and exact reference
   commit. Their original GPL-3-or-later grant is preserved. `src/arrow_output.h`
   identifies the Apache-2.0 ABI declarations separately from bigQTL's GPLv3
   buffer implementation. No numerical implementation is changed by these notices.
4. `inst/COPYRIGHTS` and `inst/licenses/` retain provenance and applicable
   upstream notices, including the FastQTL source notice, rmio/mio MIT notice,
   Armadillo copyright notice, and Apache Arrow NOTICE/Apache-2.0 text.
   These files are included in installed packages. The current supported
   header-based integration is retained; no private bigstatsr entry-point
   dependency or separately vendored bigstatsr/rmio headers are introduced.
5. Binary release builders must still record the actual incorporated dependency
   versions and arrange corresponding-source delivery and applicable notices.
   This is a release responsibility, not something satisfied solely by a
   `License` field. Any separately bundled benchmark executables need their
   own matching source/notices; none are bundled in the R package.

`GPL-3` is the selected common version because bigstatsr and rmio declare
GPL-3, while FastQTL permits version 3 or later. A permissive license for
bigQTL's original contributions would not remove GPL obligations on the
combined binary. Avoiding those obligations would require removing/replacing
the GPL-covered compiled code, obtaining suitable alternative permissions,
and resolving any adapted FastQTL code; calling the fitter an independent
implementation is not enough.

The authorized GPL-3 change is recorded here together with the original review.
Creative Commons itself recommends software-specific licenses rather than CC
licenses for program code.

## Primary sources

- [FastQTL pinned GPL text](https://github.com/francois-a/fastqtl/blob/3af620bac046b6e4ec06e26c95c7135e6d415c80/LICENCE).
- FastQTL source notices and relevant routines:
  [analysisPermutation.cpp](https://github.com/francois-a/fastqtl/blob/3af620bac046b6e4ec06e26c95c7135e6d415c80/src/analysisPermutation.cpp),
  [df.cpp](https://github.com/francois-a/fastqtl/blob/3af620bac046b6e4ec06e26c95c7135e6d415c80/src/df.cpp),
  [mle.cpp](https://github.com/francois-a/fastqtl/blob/3af620bac046b6e4ec06e26c95c7135e6d415c80/src/mle.cpp).
- [bigstatsr 1.6.2 source](https://cran.r-project.org/src/contrib/Archive/bigstatsr/bigstatsr_1.6.2.tar.gz)
  and [rmio source/license metadata](https://cran.r-project.org/package=rmio).
- [GNU GPLv3, especially sections 0, 2, 4, 5 and 6](https://www.gnu.org/licenses/gpl-3.0.en.html).
- GNU FAQ on [static/dynamic linking](https://www.gnu.org/licenses/gpl-faq.html#GPLStaticVsDynamic),
  [separate programs and aggregation](https://www.gnu.org/licenses/gpl-faq.html#MereAggregation),
  and [program output](https://www.gnu.org/licenses/gpl-faq.html#WhatCaseIsOutputGPL).
- [Creative Commons guidance on software](https://creativecommons.org/faq/#can-i-apply-a-creative-commons-license-to-software)
  and [CC BY 4.0 legal terms](https://creativecommons.org/licenses/by/4.0/legalcode.en).
