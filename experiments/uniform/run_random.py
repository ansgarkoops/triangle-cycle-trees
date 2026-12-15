# run_random.py  version 1.2  (2026-12-13: relative paths for the public release)
"""python3 run_random.py N SAMPLES START -> rand_N_START.json: near-uniform random triangulations
(sphere hull + 60n random flips, as in Section 7), one random root each."""
import os
import sys, json, time, random
import numpy as np
from collections import Counter
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from gen import sphere_hull, flip_mix
from tct_counts import counts, KEYS
N, S, S0 = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
FL = int(sys.argv[4]) if len(sys.argv) > 4 else 60
H = {k: Counter() for k in KEYS}; t0 = time.time()
for s in range(S0, S0 + S):
    rng = random.Random(1000003 * N + s); nr_ = np.random.default_rng(1000003 * N + s)
    f = flip_mix(sphere_hull(N, nr_), FL * N, rng)
    r, v0, _ = rng.choice(f)
    c = counts(f, r, v0)
    for k in KEYS: H[k][c[k]] += 1
json.dump(dict(n=N, samples=S, hist={k: dict(H[k]) for k in KEYS}), open(f"rand_{N}_{S0}.json" if FL == 60 else f"mix{FL}_{N}_{S0}.json", "w"))
print(N, S, f'{time.time()-t0:.1f}s')
