#!/usr/bin/env python3
"""Run pinned upstream interaction regression on prepared GEUVADIS inputs."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

import numpy as np
import pandas as pd
import torch

from generate_reference import (COMMIT, device_metadata, load_prepared,
                                reference_device, sha256, write_table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--prepared-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    args = parser.parse_args()
    device = reference_device(args.device)
    source = args.source.resolve()
    revision = subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
    if revision != COMMIT:
        parser.error(f"Expected pinned upstream commit {COMMIT}")
    if subprocess.check_output(["git", "-C", str(source), "diff", "HEAD", "--", "tensorqtl"], text=True):
        parser.error("Upstream reference sources have modifications")
    args.output.mkdir(parents=True, exist_ok=True)
    if any(args.output.iterdir()):
        parser.error("Output directory must be empty")
    sys.path.insert(0, str(source / "tensorqtl"))
    import core
    torch.set_num_threads(1)
    g, y, cov, samples, variants, genes, positions, coordinates, preparation = load_prepared(args.prepared_dir)
    covariate_names = pd.read_csv(args.prepared_dir / "covariates.tsv", sep="\t").columns[1:].tolist()
    # Engineering exposures derived deterministically from the first two
    # covariates. Their original covariate columns are excluded from each fit.
    configs = {"continuous": (cov[:, :1], [covariate_names[0]], cov[:, 1:]),
               "binary": ((cov[:, :1] > np.median(cov[:, 0])).astype(np.float32),
                          ["above_median_" + covariate_names[0]], cov[:, 1:]),
               "multiple": (cov[:, :2], covariate_names[:2], cov[:, 2:])}
    timings = {}
    for name, (exposure, exposure_names, design) in configs.items():
        directory = args.output / name
        directory.mkdir()
        write_table(pd.DataFrame(exposure, index=samples, columns=exposure_names).rename_axis("sample_name").reset_index(),
                    directory / "exposure.tsv")
        write_table(pd.DataFrame(design, index=samples, columns=covariate_names[-design.shape[1]:]).rename_axis("sample_name").reset_index(),
                    directory / "covariates.tsv")
        ni = exposure.shape[1]
        seconds = 0.0
        interaction_tensor = torch.tensor(exposure, device=device)
        residualizer = core.Residualizer(torch.tensor(design, device=device))
        interaction_mask = None
        if ni == 1:
            # Exact stable rank-half split from cis.map_nominal, including odd S.
            mask = np.ones(len(samples), dtype=bool)
            mask[np.argsort(exposure[:, 0], kind="stable")[:len(samples)//2]] = False
            interaction_mask = torch.tensor(mask, device=device)
        rows, leads = [], []
        for p, gene in enumerate(genes):
            coord = coordinates.loc[gene]
            eligible = ((positions["chromosome"] == coord["chromosome"])
                        & (positions["physical.pos"] >= coord["start"] - preparation["cis_window"])
                        & (positions["physical.pos"] <= coord["end"] + preparation["cis_window"]))
            ids = np.flatnonzero(eligible)
            start = perf_counter()
            gt = torch.tensor(g[ids], device=device)
            core.impute_mean(gt)
            gt, keep = core.filter_maf_interaction(gt, interaction_mask, maf_threshold_interaction=.05)
            ids = ids[keep.cpu().numpy()]
            if not len(ids):
                seconds += perf_counter() - start
                continue
            t, beta, se, _, _, _ = core.calculate_interaction_nominal(
                gt, torch.tensor(y[p:p+1], device=device), interaction_tensor, residualizer=residualizer)
            t, beta, se = [np.asarray(value.cpu().numpy()).reshape(len(ids), 1+2*ni) for value in (t, beta, se)]
            seconds += perf_counter() - start
            dof = residualizer.dof - 2*ni
            probabilities = core.get_t_pval(t, dof)
            terms = [("genotype", "")] + [("exposure", e) for e in exposure_names] + [("interaction", e) for e in exposure_names]
            for i, original in enumerate(ids):
                for j, (term, exposure_name) in enumerate(terms):
                    rows.append(dict(pheno=gene, snp=variants[original], term=term, exposure=exposure_name,
                                     beta=float(beta[i, j]), se=float(se[i, j]), t_stat=float(t[i, j]),
                                     pvalue=float(probabilities[i, j]), df=dof))
            winner = np.nanargmax(np.abs(t[:, 1+ni:]).max(axis=1))
            leads.append(dict(pheno=gene, snp=variants[ids[winner]]))
        timings[name] = seconds
        write_table(pd.DataFrame(rows), directory / "nominal.tsv")
        write_table(pd.DataFrame(leads), directory / "lead.tsv")
    manifest = dict(source_commit=revision, torch=torch.__version__, device=str(device), runtime=device_metadata(device),
                    regression_seconds=timings, dtype="float32",
                    samples=len(samples), phenotypes=len(genes), maf_threshold_interaction=.05,
                    source_hashes={name: sha256(source / "tensorqtl" / name) for name in ["core.py", "cis.py"]},
                    input_hashes={name: sha256(args.prepared_dir / name) for name in ["dosages.f32", "expression.tsv", "covariates.tsv", "coordinates.tsv", "variants.tsv"]},
                    configurations={name: dict(exposures=values[1], covariates=values[2].shape[1]) for name, values in configs.items()},
                    files={str(p.relative_to(args.output)): sha256(p) for p in sorted(args.output.rglob("*.tsv"))})
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
