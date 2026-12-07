"""Generate ungrouped GEUVADIS discovery and independent signals with tensorQTL v1.0.10."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

import numpy as np
import pandas as pd
import torch

from generate_reference import (COMMIT, SEED, device_metadata, load_prepared,
                                matrix_table, reference_device, write_table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--prepared-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--permutations", type=int, default=128)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    args = parser.parse_args()
    device = reference_device(args.device)
    revision = subprocess.check_output(["git", "-C", args.source, "rev-parse", "HEAD"], text=True).strip()
    if revision != COMMIT or subprocess.run(["git", "-C", args.source, "diff", "--quiet",
                                              "HEAD", "--", "tensorqtl"]).returncode:
        parser.error("Use an unmodified checkout of the pinned tensorQTL release")
    if args.permutations < 2:
        parser.error("At least two permutations are required")
    if device.type == "cpu" and torch.cuda.is_available():
        parser.error("Set CUDA_VISIBLE_DEVICES='' for stock map_cis on CPU")
    args.output.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(args.source.resolve() / "tensorqtl"))
    import cis

    torch.set_num_threads(1)
    g, y, cov, samples, variants, genes, pos, coord, info = load_prepared(args.prepared_dir)
    genotype = pd.DataFrame(g, index=variants, columns=samples)
    phenotype = pd.DataFrame(y, index=genes, columns=samples)
    positions = pd.DataFrame(dict(chrom=pos.chromosome.values, pos=pos["physical.pos"].values), index=variants)
    coordinates = coord.rename(columns={"chromosome": "chr"}).loc[genes]
    covariates = pd.DataFrame(cov, index=samples)
    rng = np.random.RandomState(SEED)
    orders = np.array([rng.permutation(len(samples)) for _ in range(args.permutations)])
    write_table(matrix_table(orders.T + 1, samples, [f"perm_{i+1}" for i in range(len(orders))],
                             "sample_id"), args.output / "fixed_permutations.tsv")
    # Capture the actual null vector and verify the orders at the public map_cis call.
    original = cis.calculate_cis_permutations
    maxima = []
    def capture(*arguments, **kwargs):
        if not maxima and (arguments[2].device != device or
                           not np.array_equal(arguments[2].cpu().numpy(), orders)):
            raise ValueError("Reference did not use the requested device and saved orders")
        result = original(*arguments, **kwargs)
        maxima.append(result[3].cpu().numpy().copy())
        return result

    cis.calculate_cis_permutations = capture
    settings = dict(nperm=args.permutations, seed=SEED, window=info["cis_window"], verbose=False)
    start = perf_counter()
    try:
        discovery = cis.map_cis(genotype, positions, phenotype, coordinates, covariates, **settings)
    finally:
        cis.calculate_cis_permutations = original
    discovery_seconds = perf_counter() - start
    write_table(matrix_table(np.stack(maxima), discovery.index, [str(i+1) for i in range(len(orders))],
                             "phenotype_id"), args.output / "maxima.tsv")
    marginal = args.output / "marginal.tsv"
    write_table(discovery.rename_axis("phenotype_id").reset_index(), marginal)
    # post.calculate_qvalues invokes the R qvalue package on pval_beta.
    script = """
    file <- commandArgs(trailingOnly=TRUE)[1]
    d <- read.delim(file, check.names=FALSE)
    q <- qvalue::qvalue(d$pval_beta)
    options(digits=17)
    write.table(data.frame(phenotype_id=d$phenotype_id, qval=q$qvalues),
      file.path(dirname(file),'qvalues.tsv'), row.names=FALSE, quote=FALSE, sep='\\t')
    """
    start = perf_counter()
    subprocess.run([args.rscript, "--vanilla", "-e", script, str(marginal)], check=True)
    calibration_seconds = perf_counter() - start
    qvalues = pd.read_csv(args.output / "qvalues.tsv", sep="\t").set_index("phenotype_id")
    discovery["qval"] = qvalues.qval
    start = perf_counter()
    passing = discovery.qval <= .05
    if passing.any():
        calls = cis.map_independent(genotype, positions, discovery, phenotype, coordinates,
                                    covariates, **settings)
    else:
        calls = pd.DataFrame(columns=["phenotype_id", "variant_id", "rank"])
    independent_seconds = perf_counter() - start
    if calls.empty and "phenotype_id" not in calls:
        calls = pd.DataFrame(columns=["phenotype_id", "variant_id", "rank"])
    write_table(calls, args.output / "independent.tsv")
    manifest = dict(commit=COMMIT, seed=SEED, permutations=args.permutations, torch=torch.__version__,
                    device=str(device), runtime=device_metadata(device),
                    discovery_seconds=discovery_seconds, qvalue_seconds=calibration_seconds,
                    independent_seconds=independent_seconds, genes=len(genes), samples=len(samples), variants=len(variants),
                    prepared_manifest_sha256=sha256((args.prepared_dir / "inputs.json").read_bytes()).hexdigest(),
                    discoveries=int((discovery.qval <= .05).sum()), independent_calls=len(calls),
                    cutoff=float(discovery.loc[passing, "pval_beta"].max()) if passing.any() else None)
    (args.output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

if __name__ == "__main__":
    main()
