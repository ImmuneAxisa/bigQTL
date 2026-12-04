#!/usr/bin/env python3
"""Check every decoded PLINK panel value against the native float32 cache."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
import pgenlib
p = argparse.ArgumentParser()
p.add_argument('prepared', type=Path)
p.add_argument('panel_prefix', type=Path)
p.add_argument('report', type=Path)
a = p.parse_args()
with (a.prepared / 'variants.tsv').open() as f:
    ids = [row['marker.ID'] for row in csv.DictReader(f, delimiter='\t')]
with (a.prepared / 'samples.tsv').open() as f:
    samples = list(csv.DictReader(f, delimiter='\t'))
with Path(str(a.panel_prefix) + '.pvar').open() as f:
    pvar = list(csv.DictReader((line for line in f if not line.startswith('##')), delimiter='\t'))
lookup = {row['ID']: i for i, row in enumerate(pvar)}
assert len(ids) == len(pvar) == len(lookup)
raw = np.memmap(a.prepared / 'dosages.f32', dtype='<f4', mode='r', shape=(len(ids),len(samples)))
x = np.empty(len(samples), dtype=np.float64)
non_integral = 0
with pgenlib.PgenReader(bytes(str(a.panel_prefix) + '.pgen', 'utf8'), raw_sample_ct=len(samples)) as r:
    for i, id in enumerate(ids):
        r.read_dosages(lookup[id],x)
        assert np.array_equal(x,raw[i]), id
        non_integral += int(np.count_nonzero(x != np.rint(x)))
report = dict(samples=len(samples), variants=len(ids), exact_equal_values=raw.size,
              non_integral_values=non_integral,
              dosages_f32_sha256=hashlib.sha256((a.prepared/'dosages.f32').read_bytes()).hexdigest())
a.report.write_text(json.dumps(report,indent=2)+'\n')
print(report)
