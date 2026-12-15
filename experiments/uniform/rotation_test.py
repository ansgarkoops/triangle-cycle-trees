# rotation_test.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Does the choice of v0 (rotation of the base edge around the root) change any counted variable?"""
import os
import sys, random
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from gen import sphere_hull, flip_mix
from ps_sampler import sample
from tct_counts import counts, KEYS
from collections import defaultdict
rng = random.Random(3); diff = defaultdict(int); tot = 0
for g in range(20):
    f = sample(255, rng)
    nb = defaultdict(list)
    for a, b, c in f: nb[a].append(b)
    for r in rng.sample(sorted(nb), 10):
        vals = [counts(f, r, v0) for v0 in nb[r]]; tot += 1
        for k in KEYS:
            if len({v[k] for v in vals}) > 1: diff[k] += 1
print('roots tested', tot, 'variables that changed with v0:', dict(diff))
