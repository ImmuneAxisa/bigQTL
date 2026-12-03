#!/usr/bin/env python3
"""Prepare the tensorQTL example for the bigQTL benchmark."""

import argparse
import bisect
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time
from urllib.request import urlopen

import numpy as np
import pgenlib


COMMIT = "0c4db65a0cdc47f3b824ae530b89d270ef5e0096"
PREFIX = "GEUVADIS.445_samples."
GENO = PREFIX + "GRCh38.20170504.maf01.filtered.nodup.chr18"
ASSETS = {
    GENO + ".pgen": (24290193, "71b72570eb7326ae97084a7b2576cf759e269800001636c5dc51318943465173"),
    GENO + ".pvar": (28327814, "98ce39cf8cb71f7d2080d1577315780aaf0d2d4748c9e6a8ccfd9cb642d89ba8"),
    GENO + ".psam": (4459, "e8e757f42399bd7ee7065f365a4b3e7c5134170b71219ad5280331efb3bc14a4"),
    PREFIX + "expression.bed.gz": (27631128, "2e05f173907e4ba1e9fa4d5c5ad5389d2852f5aaf0eda72dc5c9d6865a80f562"),
    PREFIX + "covariates.txt": (195635, "9272de9fff68985b34f78fbdb5c4e393ae776949f70d2463b04d8c4bd94a27cf"),
}


def assets(cache):
    cache.mkdir(parents=True, exist_ok=True)
    for name, (size, checksum) in ASSETS.items():
        path = cache / name
        if not path.exists():
            url = f"https://raw.githubusercontent.com/broadinstitute/tensorqtl/{COMMIT}/example/data/{name}"
            partial = path.with_suffix(path.suffix + ".part")
            with urlopen(url, timeout=120) as source, partial.open("wb") as target:
                shutil.copyfileobj(source, target)
            partial.replace(path)
        with path.open("rb") as source:
            if path.stat().st_size != size or hashlib.file_digest(source, "sha256").hexdigest() != checksum:
                raise ValueError(f"Size or SHA256 mismatch: {path}")


def write_tsv(path, rows):
    with path.open("w", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def align_samples(source, target):
    if len(set(source)) != len(source) or set(source) != set(target):
        raise ValueError("Expected the same unique 445 GEUVADIS samples in each asset")
    sample_index = {sample: index for index, sample in enumerate(source)}
    return [sample_index[sample] for sample in target]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work_dir", type=Path)
    parser.add_argument("--genes", type=int, default=8, help="first N chr18 phenotypes in BED order, 1–301")
    parser.add_argument("--window", type=int, default=1000000, help="inclusive half-window in bases")
    parser.add_argument("--reference", action="store_true", help="also export and index matching FastQTL inputs")
    args = parser.parse_args()
    if not 1 <= args.genes <= 301 or args.window < 0:
        parser.error("--genes must be 1–301 and --window must be nonnegative")
    if args.reference and any(shutil.which(exe) is None for exe in ("bgzip", "tabix")):
        parser.error("--reference requires bgzip and tabix on PATH")
    root = args.work_dir.resolve()
    start = time.perf_counter()
    cache = root / "assets"
    assets(cache)
    asset_seconds = time.perf_counter() - start
    out = root / f"genes-{args.genes}-window-{args.window}"
    out.mkdir(exist_ok=True)
    start = time.perf_counter()

    with (cache / (GENO + ".psam")).open() as stream:
        samples = [row["#IID"] for row in csv.DictReader(stream, delimiter="\t")]
    assert len(samples) == len(set(samples)) == 445
    with gzip.open(cache / (PREFIX + "expression.bed.gz"), "rt") as stream:
        rows = csv.reader(stream, delimiter="\t")
        bed_index = align_samples(next(rows)[4:], samples)
        bed = []
        for row in rows:
            if row[0] == "chr18":
                bed.append(row)
                if len(bed) == args.genes:
                    break
    coords = [(row[3], row[0], int(row[2]), int(row[2])) for row in bed]
    tss = [c[2] for c in coords]
    if tss != sorted(tss) or any(int(row[2]) - int(row[1]) != 1 for row in bed):
        raise ValueError("Expected sorted one-base chr18 TSS intervals")
    expression = [[row[4 + index] for index in bed_index] for row in bed]
    with (cache / (PREFIX + "covariates.txt")).open() as stream:
        rows = csv.reader(stream, delimiter="\t")
        cov_index = align_samples(next(rows)[1:], samples)
        covars = [(row[0], *(row[index + 1] for index in cov_index)) for row in rows]

    selected = []
    with (cache / (GENO + ".pvar")).open() as stream:
        rows = csv.reader((line for line in stream if not line.startswith("##")), delimiter="\t")
        if next(rows)[:5] != ["#CHROM", "POS", "ID", "REF", "ALT"]:
            raise ValueError("Unexpected PVAR header")
        for index, row in enumerate(rows):
            pos = int(row[1])
            lower = bisect.bisect_left(tss, pos - args.window)
            if row[0] == "chr18" and lower < len(tss) and tss[lower] <= pos + args.window:
                if "," in row[4]:
                    raise ValueError(f"Multiallelic PGEN site: {row[2]}")
                selected.append((index, row))
    if not selected or len({row[2] for _, row in selected}) != len(selected):
        raise ValueError("Expected nonempty, unique cis genotypes")

    write_tsv(out / "samples.tsv", [("sample_name",), *((sample,) for sample in samples)])
    write_tsv(out / "coordinates.tsv", [("pheno_name", "chromosome", "start", "end"), *coords])
    write_tsv(out / "expression.tsv", [("sample_name", *(c[0] for c in coords)),
             *((sample, *values) for sample, values in zip(samples, zip(*expression)))])
    write_tsv(out / "covariates.tsv", [("sample_name", *(row[0] for row in covars)),
             *((sample, *values) for sample, values in zip(samples, zip(*(r[1:] for r in covars))))])

    imputed_count = 0
    kept = []
    ref_seconds = 0
    vcf_path = out / "reference.vcf"
    with pgenlib.PgenReader(bytes(cache / (GENO + ".pgen")), raw_sample_ct=len(samples)) as reader, \
            (out / "dosages.f32").open("wb") as binary, vcf_path.open("w") as vcf:
        if args.reference:
            vcf.write('##fileformat=VCFv4.2\n##contig=<ID=chr18>\n'
                      '##FORMAT=<ID=DS,Number=1,Type=Float,Description="ALT dosage">\n')
            vcf.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *samples]) + "\n")
        for offset in range(0, len(selected), 1024):
            chunk = selected[offset:offset + 1024]
            dosages = np.empty((len(chunk), len(samples)), dtype=np.float32)
            reader.read_dosages_list(np.array([index for index, _ in chunk], dtype=np.uint32), dosages)
            for (_, row), values in zip(chunk, dosages):
                missing = values == -9
                present = values[~missing]
                if not len(present) or present.min() == present.max():
                    continue
                if not np.all(np.isfinite(present)) or present.min() < 0 or present.max() > 2:
                    raise ValueError(f"Invalid dosage: {row[2]}")
                imputed_count += int(missing.sum())
                if missing.any():
                    values[missing] = present.mean(dtype=np.float64)
                values.astype("<f4", copy=False).tofile(binary)
                kept.append((row[0], row[1], row[2], row[3], row[4]))
                if args.reference:
                    vcf_start = time.perf_counter()
                    vcf.write("\t".join([*row[:5], ".", "PASS", ".", "DS",
                                         *(format(float(value), ".9g") for value in values)]) + "\n")
                    ref_seconds += time.perf_counter() - vcf_start

    write_tsv(out / "variants.tsv", [
        ("chromosome", "physical.pos", "marker.ID", "allele2", "allele1"), *kept])
    prepare_seconds = time.perf_counter() - start - ref_seconds
    if args.reference:
        start = time.perf_counter()
        bed_path = out / "reference.bed"
        write_tsv(bed_path, [("#chr", "start", "end", "gene_id", *samples),
                             *[(*row[:4], *values) for row, values in zip(bed, expression)]])
        write_tsv(out / "reference.covariates.txt", [("id", *samples), *covars])
        for path, preset in [(vcf_path, "vcf"), (bed_path, "bed")]:
            subprocess.run(["bgzip", "-f", str(path)], check=True)
            subprocess.run(["tabix", "-f", "-p", preset, str(path) + ".gz"], check=True)
        ref_seconds += time.perf_counter() - start
    else:
        vcf_path.unlink()
    manifest = {
        "tensorqtl_commit": COMMIT,
        "asset_hashes": {name: checksum for name, (_, checksum) in ASSETS.items()},
        "samples": len(samples), "phenotypes": len(coords), "variants": len(kept),
        "cis_window": args.window, "covariates": len(covars), "mean_imputed_dosages": imputed_count,
        "asset_fetch_verify_seconds": asset_seconds, "pgen_prepare_seconds": prepare_seconds,
        "reference_format_index_seconds": ref_seconds if args.reference else None,
        "reference": args.reference,
    }
    (out / "inputs.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main()
