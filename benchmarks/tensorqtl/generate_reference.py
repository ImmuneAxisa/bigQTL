#!/usr/bin/env python3
"""Regenerate CPU oracles by executing the unmodified tensorQTL v1.0.10 sources."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
from time import perf_counter

import numpy as np
import pandas as pd
import scipy
import torch

COMMIT = "7891947d45f58ac941211538ae7d6e63caa9a9cb"
TAG_OBJECT = "85fbf69c24f80c5fb77f65265d067aa3c84e9e52"
SEED = 1731


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_table(frame, path):
    frame.to_csv(path, sep="\t", index=False, float_format="%.17g")


def matrix_table(values, row_ids, columns, key):
    result = pd.DataFrame(values, columns=columns)
    result.insert(0, key, row_ids)
    return result


def synthetic_inputs():
    rng = np.random.RandomState(SEED)
    samples = [f"sample_{i+1:02}" for i in range(64)]
    variants = [f"variant_{i+1}" for i in range(8)]
    g = rng.binomial(2, 0.35, (8, 64)).astype(np.float32)
    g[2] = 2 - g[0]
    g[3] = g[0]
    g[4, :8] = [0, 0.5, 0.50001, 1, 1.49999, 1.5, 1.50001, 2]
    g[5, [3, 10, 28]] = -9
    g[6] = 1
    cov = rng.normal(size=(64, 2)).astype(np.float32)
    imputed = g.copy()
    missing = imputed[5] == -9
    imputed[5, missing] = imputed[5, ~missing].mean()
    y = np.vstack([
        1.8 * imputed[0] + 1.4 * imputed[1] + cov[:, 0] + rng.normal(0, .35, 64),
        -.8 * imputed[4] + .7 * cov[:, 1] + rng.normal(0, .8, 64),
    ]).astype(np.float32)
    return g, y, cov, samples, variants, ["gene_1", "gene_2"]


def load_prepared(path):
    info = json.loads((path / "inputs.json").read_text())
    expression = pd.read_csv(path / "expression.tsv", sep="\t", index_col=0)
    covariates = pd.read_csv(path / "covariates.tsv", sep="\t", index_col=0)
    variants = pd.read_csv(path / "variants.tsv", sep="\t")
    coordinates = pd.read_csv(path / "coordinates.tsv", sep="\t").set_index("pheno_name")
    samples = pd.read_csv(path / "samples.tsv", sep="\t")["sample_name"].tolist()
    assert expression.index.tolist() == samples == covariates.index.tolist()
    g = np.fromfile(path / "dosages.f32", dtype="<f4").reshape(info["variants"], len(samples))
    return (g, expression.to_numpy(dtype=np.float32).T,
            covariates.to_numpy(dtype=np.float32), samples,
            variants["marker.ID"].tolist(), expression.columns.tolist(),
            variants, coordinates, info)


def reference_device(requested):
    if requested == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA is unavailable in the selected Python PyTorch environment")
    return torch.device("cuda:0" if requested == "cuda" else "cpu")


def device_metadata(device):
    info = {"device": str(device), "torch": torch.__version__}
    if device.type == "cuda":
        info.update(cuda=torch.version.cuda, gpu=torch.cuda.get_device_name(device),
                    peak_allocated_bytes=torch.cuda.max_memory_allocated(device),
                    peak_reserved_bytes=torch.cuda.max_memory_reserved(device))
    return info


def nominal_tables(core, cis, g, y, cov, variants, genes, dtype, device="cpu"):
    gt = torch.tensor(g, dtype=dtype, device=device)
    core.impute_mean(gt)
    yt = torch.tensor(y, dtype=dtype, device=device)
    residualizer = core.Residualizer(torch.tensor(cov, dtype=dtype, device=device)) if cov.shape[1] else None
    r, gv, yv = core.calculate_corr(gt, yt, residualizer, return_var=True)
    df = residualizer.dof if residualizer else g.shape[1] - 2
    rows = []
    r, gv, yv = (value.cpu().numpy() for value in (r, gv, yv))
    for p, gene in enumerate(genes):
        result = cis.calculate_cis_nominal(gt, yt[p], residualizer)
        t, beta, se, af, carriers, counts = (value.cpu().numpy() for value in result)
        probabilities = core.get_t_pval(t, df)
        for v, variant in enumerate(variants):
            rows.append(dict(variant_id=variant, phenotype_id=gene,
                             cor=float(r[v, p]), beta=float(beta[v]), se=float(se[v]),
                             t_stat=float(t[v]), pvalue=float(probabilities[v]),
                             genotype_var=float(gv[v]), phenotype_var=float(yv[p]), df=df))
    allele = pd.DataFrame(dict(variant_id=variants, af=af, ma_samples=carriers, ma_count=counts))
    return pd.DataFrame(rows), allele, gt.cpu().numpy()


def permutation_tables(core, cis, g, y, cov, variants, genes, orders, device="cpu"):
    gt = torch.tensor(g, dtype=torch.float32, device=device)
    core.impute_mean(gt)
    residualizer = core.Residualizer(torch.tensor(cov, device=device)) if cov.shape[1] else None
    df = residualizer.dof if residualizer else g.shape[1] - 2
    maxima, summaries = [], []
    for p, gene in enumerate(genes):
        r, ratio, winner, null, _ = cis.calculate_cis_permutations(
            gt, torch.tensor(y[p], device=device), torch.tensor(orders, device=device), residualizer)
        observed = float(r * r)
        p_beta, a, b, effective_df, p_effective = core.calculate_beta_approx_pval(
            null.cpu().numpy(), observed, df)
        null = null.cpu()
        maxima.extend(dict(phenotype_id=gene, permutation=j+1, r2_max=float(value))
                      for j, value in enumerate(null))
        count = int((null.cpu().numpy() >= observed).sum())
        summaries.append(dict(phenotype_id=gene, variant_id=variants[int(winner)],
                              cor=float(r), std_ratio=float(ratio), df=df,
                              exceedances=count, p_empirical=(count+1)/(len(orders)+1),
                              effective_df=float(effective_df), shape1=float(a), shape2=float(b),
                              p_effective=float(p_effective), p_beta=float(p_beta)))
    return pd.DataFrame(maxima), pd.DataFrame(summaries)


def independent_fixture(core, cis, g, y, cov, samples, variants, genes, output, nperm):
    g, y = g.copy(), y.copy()
    rng = np.random.RandomState(3)
    # A noisy proxy is the marginal lead. Backward rescanning replaces it
    # with a causal variant after the other causal variant enters the model.
    g[2] = np.clip(.5*g[0] + .5*g[1] + rng.normal(0, .01, len(samples)), 0, 2)
    y[0] = 1.8*g[0] + 1.4*g[1] + cov[:, 0] + rng.normal(0, .05, len(samples))
    write_table(matrix_table(g, variants, samples, "variant_id"), output / "independent_genotype.tsv")
    write_table(matrix_table(y, genes, samples, "phenotype_id"), output / "independent_phenotype.tsv")
    genotype = pd.DataFrame(g, index=variants, columns=samples)
    positions = pd.DataFrame({"chrom": "chr1", "pos": np.arange(len(variants))*10+100}, index=variants)
    phenotype = pd.DataFrame(y, index=genes, columns=samples)
    coordinates = pd.DataFrame({"chr": "chr1", "start": 130, "end": 130}, index=genes)
    covariates = pd.DataFrame(cov, index=samples)
    discovery = cis.map_cis(genotype, positions, phenotype, coordinates, covariates,
                            nperm=nperm, seed=SEED, window=1000, verbose=False)
    # Deliberately supplied discovery membership exercises map_independent without
    # pretending that a two-gene qvalue estimate is a cohort-wide discovery oracle.
    discovery["qval"] = 0.01
    write_table(discovery.rename_axis("phenotype_id").reset_index(), output / "independent_input.tsv")
    trace = []
    cutoff = float(discovery["pval_beta"].max())
    original = cis.calculate_cis_permutations
    original_residualizer = cis.Residualizer
    imputed = torch.tensor(g)
    core.impute_mean(imputed)

    class TracedResidualizer(original_residualizer):
        def __init__(self, covariate_tensor):
            super().__init__(covariate_tensor)
            self.conditioning_ids = []
            for dosage in covariate_tensor[:, cov.shape[1]:].t().numpy():
                matches = np.flatnonzero(np.all(np.isclose(imputed.numpy(), dosage, atol=1e-6), axis=1))
                self.conditioning_ids.append(variants[int(matches[0])])


    def capture(*args, **kwargs):
        result = original(*args, **kwargs)
        r, ratio, winner, null, _ = result
        residualizer = kwargs.get("residualizer")
        df = residualizer.dof if residualizer else g.shape[1] - 2
        calibrated = core.calculate_beta_approx_pval(null.numpy(), float(r*r), df)
        phenotype = args[1].numpy()
        gene = genes[next(i for i, row in enumerate(y) if np.array_equal(row, phenotype))]
        trace.append(dict(call=len(trace)+1, phenotype_id=gene, variant_id=variants[int(winner)],
                          conditioning_ids=";".join(residualizer.conditioning_ids),
                          cor=float(r), df=df, p_beta=float(calibrated[0]), cutoff=cutoff,
                          passes=bool(calibrated[0] <= cutoff)))
        return result

    cis.calculate_cis_permutations = capture
    cis.Residualizer = TracedResidualizer
    try:
        result = cis.map_independent(genotype, positions, discovery, phenotype, coordinates,
                                     covariates, nperm=nperm, seed=SEED, window=1000,
                                     verbose=False)
    finally:
        cis.calculate_cis_permutations = original
        cis.Residualizer = original_residualizer
    assert discovery.loc["gene_1", "variant_id"] == "variant_3"
    assert result.loc[result["phenotype_id"] == "gene_1", "variant_id"].tolist() == ["variant_2", "variant_1"]
    write_table(result.reset_index(drop=True), output / "independent.tsv")
    write_table(pd.DataFrame(trace), output / "independent_trace.tsv")


def qvalue_fixture(output, rscript):
    # This fixture tests cohort-wide qvalue calibration independently of the
    # two-gene regression fixture and of the GEUVADIS workload.
    rng = np.random.RandomState(SEED)
    p = rng.permutation(np.concatenate([np.geomspace(1e-10, .01, 40), (np.arange(160)+.5)/160]))
    write_table(pd.DataFrame({"phenotype_id": [f"calibration_{i+1}" for i in range(len(p))],
                              "p_beta": p}), output / "qvalue_input.tsv")
    script = r"""
args <- commandArgs(trailingOnly = TRUE)
panel <- read.delim(file.path(args[[1L]], "qvalue_input.tsv"))
fit <- qvalue::qvalue(panel$p_beta)
panel$qvalue <- fit$qvalues
panel$passes <- panel$qvalue <= 0.05
options(digits = 17)
write.table(panel, file.path(args[[1L]], "qvalues.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
meta <- data.frame(R = as.character(getRversion()), qvalue_version = as.character(packageVersion("qvalue")),
                   pi0 = fit$pi0, fdr = 0.05, cutoff = max(panel$p_beta[panel$passes]),
                   discoveries = sum(panel$passes), lambda = paste(fit$lambda, collapse = ";"))
write.table(meta, file.path(args[[1L]], "qvalue_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
"""
    subprocess.run([rscript, "--vanilla", "-e", script, str(output.resolve())], check=True)
    return pd.read_csv(output / "qvalue_summary.tsv", sep="\t").iloc[0].to_dict()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Unmodified v1.0.10 Git checkout")
    parser.add_argument("--output", type=Path, required=True, help="New output directory")
    parser.add_argument("--prepared-dir", type=Path, help="Existing prepare_geuvadis.R output")
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    parser.add_argument("--permutations", type=int, default=256)
    parser.add_argument("--rscript", default="Rscript", help="Rscript with qvalue for the synthetic calibration fixture")
    args = parser.parse_args()
    device = reference_device(args.device)
    if device.type == "cuda" and not args.prepared_dir:
        parser.error("CUDA generation requires --prepared-dir")
    if args.permutations < 2:
        parser.error("At least two permutations are needed for beta fitting")
    source = args.source.resolve()
    revision = subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
    if revision != COMMIT:
        parser.error(f"Expected source commit {COMMIT}, received {revision}")
    if subprocess.check_output(["git", "-C", str(source), "diff", "HEAD", "--", "tensorqtl"], text=True):
        parser.error("Reference source has modified tensorqtl files")
    args.output.mkdir(parents=True, exist_ok=True)
    if any(args.output.iterdir()):
        parser.error("Output directory must be empty")
    sys.path.insert(0, str(source / "tensorqtl"))
    import core
    import cis
    torch.set_num_threads(1)
    torch.manual_seed(SEED)
    if args.prepared_dir:
        g, y, cov, samples, variants, genes, positions, coordinates, preparation = load_prepared(args.prepared_dir)
    else:
        g, y, cov, samples, variants, genes = synthetic_inputs()
    rng = np.random.RandomState(SEED)
    orders = np.array([rng.permutation(len(samples)) for _ in range(args.permutations)])
    write_table(matrix_table(orders.T+1, samples, [f"perm_{i+1}" for i in range(len(orders))], "sample_id"),
                args.output / "fixed_permutations.tsv")
    if not args.prepared_dir:
        write_table(matrix_table(g, variants, samples, "variant_id"), args.output / "genotype.tsv")
        write_table(matrix_table(y, genes, samples, "phenotype_id"), args.output / "phenotype.tsv")
        write_table(matrix_table(cov, samples, ["covariate_1", "covariate_2"], "sample_id"), args.output / "covariates.tsv")
        for name, dtype, design in [("nominal", torch.float32, cov),
                                    ("nominal_double", torch.float64, cov),
                                    ("nominal_no_covariates", torch.float32, cov[:, :0])]:
            kernel_g = torch.tensor(g)
            core.impute_mean(kernel_g)
            nominal, allele, imputed = nominal_tables(core, cis, kernel_g.numpy(), y, design, variants, genes, dtype)
            write_table(nominal, args.output / f"{name}.tsv")
        _, allele, imputed = nominal_tables(core, cis, g, y, cov, variants, genes, torch.float32)
        write_table(allele, args.output / "alleles.tsv")
        write_table(matrix_table(imputed, variants, samples, "variant_id"), args.output / "imputed_genotype.tsv")
        maxima, summary = permutation_tables(core, cis, g, y, cov, variants, genes, orders)
        write_table(maxima, args.output / "permutation_maxima.tsv")
        write_table(summary, args.output / "permutation_summary.tsv")
        independent_fixture(core, cis, g, y, cov, samples, variants, genes, args.output, args.permutations)
        qvalue_meta = qvalue_fixture(args.output, args.rscript)
    else:
        # Save complete nominal rows externally; compact gene-level permutation
        # results keep this useful as a reference without committing the full panel.
        nominal_rows, maxima_rows, summaries = [], [], []
        nominal_seconds = permutation_seconds = 0.0
        for p, gene in enumerate(genes):
            coord = coordinates.loc[gene]
            mask = ((positions["chromosome"] == coord["chromosome"])
                    & (positions["physical.pos"] >= coord["start"]-preparation["cis_window"])
                    & (positions["physical.pos"] <= coord["end"]+preparation["cis_window"]))
            selected = positions.index[mask].to_numpy()
            ids = [variants[v] for v in selected]
            start = perf_counter()
            nominal, _, _ = nominal_tables(core, cis, g[selected], y[p:p+1], cov, ids, [gene], torch.float32, device)
            nominal_seconds += perf_counter() - start
            start = perf_counter()
            maxima, summary = permutation_tables(core, cis, g[selected], y[p:p+1], cov, ids, [gene], orders, device)
            permutation_seconds += perf_counter() - start
            nominal_rows.append(nominal)
            maxima_rows.append(maxima)
            summaries.append(summary)
        write_table(pd.concat(nominal_rows), args.output / "nominal.tsv")
        write_table(pd.concat(maxima_rows), args.output / "permutation_maxima.tsv")
        write_table(pd.concat(summaries), args.output / "permutation_summary.tsv")
    manifest = dict(tensorqtl_release="v1.0.10", tag_object=TAG_OBJECT, source_commit=COMMIT,
                    source_hashes={name: sha256(source / "tensorqtl" / name)
                                   for name in ["core.py", "cis.py", "genotypeio.py", "post.py"]},
                    python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    pandas=pd.__version__, torch=torch.__version__, device=str(device), runtime=device_metadata(device), threads=1,
                    seed=SEED, permutations=args.permutations, samples=len(samples),
                    phenotypes=len(genes), variants=len(variants), precision="float32 with float64 diagnostic",
                    diagnostic_input="double diagnostic uses float32-imputed G converted to double",
                    independent_qvalues="supplied qval=0.01 is recorded in independent_input.tsv",
                    qvalue_calibration=qvalue_meta if not args.prepared_dir else "separate synthetic calibration fixture",
                    tolerances=dict(effect_atol=2e-6, effect_rtol=2e-5, correlation_atol=2e-6,
                                    log_pvalue_atol=2e-4),
                    files={p.name: sha256(p) for p in sorted(args.output.iterdir()) if p.is_file()})
    if args.prepared_dir:
        manifest["nominal_seconds"] = nominal_seconds
        manifest["permutation_seconds"] = permutation_seconds
        manifest["preparation"] = preparation
        manifest["prepared_hashes"] = {p.name: sha256(p) for p in sorted(args.prepared_dir.iterdir())
                                       if p.is_file() and p.suffix in [".tsv", ".f32", ".json"]}
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True)+"\n")


if __name__ == "__main__":
    main()
