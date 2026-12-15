# find_leaves.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Scan the n = 255 sample of run_random.py (same seeds, sphere hull + 60n flips, random root) for the first
graphs whose TCT has 10, 20 and 30 leaves; then root every vertex of each (v0 = its first neighbour)."""
import os
import sys, json, random
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from gen import sphere_hull, flip_mix
from tct_counts import counts, KEYS
N = 255; want = {10: None, 20: None, 30: None}
for s in range(10000):
    rng = random.Random(1000003 * N + s); nr_ = np.random.default_rng(1000003 * N + s)
    f = flip_mix(sphere_hull(N, nr_), 60 * N, rng)
    r, v0, _ = rng.choice(f)
    L = counts(f, r, v0)['leaves']
    if L in want and want[L] is None:
        want[L] = (s, f, r); print('leaves', L, 'seed', s, flush=True)
    if all(want.values()): break
out = {}
for L, (s, f, r0) in want.items():
    first = {}
    for a, b, c in f: first.setdefault(a, b)
    rows = []
    for v in sorted(first):
        c = counts(f, v, first[v]); c['root'] = v; rows.append(c)
    out[L] = dict(seed=s, sample_root=r0, rows=rows)
json.dump(out, open('three_graphs.json', 'w'))
print('done')
