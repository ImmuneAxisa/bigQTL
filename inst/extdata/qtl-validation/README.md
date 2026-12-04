# Recorded QTL validation evidence

These small CSV snapshots let the validation vignette build without downloading
GEUVADIS or executing external programs. Values are generated association
statistics from the public pinned tensorQTL example, not participant-level data.

- `fastqtl-current-summary.csv`: full 61,550-pair summary from
  `benchmarks/fastqtl-current-nominal.json`.
- `fastqtl-current-plot.csv`: 2,000 rank-spaced nominal p-value rows plus any
  additional per-feature leads from the full joined nominal CSV.
- `fastqtl-historical-leads.csv`: the eight paired locus beta/empirical values
  from `benchmarks/univlinreg-permutation-comparison.csv`.
- `plink-summary.csv`, `plink-permutations.csv`, and `plink-leads.csv`: full-panel
  nominal and EMP1/EMP2 summaries from `benchmarks/plink-results.json` and the
  joined `plink-nominal-pairs.csv.gz`. Unsaturated EMP2 rows are reported apart
  from the point mass at one.
- `plink-plot.csv`: 2,000 rank-spaced nominal p-value rows plus additional leads;
  its empirical columns correspond to those same SNP–feature pairs.
- `timings.csv`: recorded medians/ranges from the historical FastQTL panel,
  native Arrow nominal panel, joint-conditioning subset and current PLINK run.
  The vignette identifies build/workload/output differences.

Full comparison files and reproducible commands are in the repository's
`benchmarks` directory. Plot samples preserve source values without rounding.
The vignette's agreement summaries use all pairs, not just plotted samples.
