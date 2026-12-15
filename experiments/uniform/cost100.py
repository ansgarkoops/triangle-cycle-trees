# cost100.py  version 1.1  (2026-12-13: relative paths for the public release)
"""python3 cost100.py COUNT SEED0 -> cost100_SEED0.jsonl: exactly uniform triangulations with n = 100, random root;
TCT bits/vertex (paper's coder), Edgebreaker CM-sel bits/vertex, TCT counts and graph features."""
import os
import sys, json, random
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '.'))
from ps_sampler import sample
from coder_bits import tct_bpv
from edgebreaker import clers
from eb2 import eb_cost
from tct_counts import counts
N = 100; C, S0 = int(sys.argv[1]), int(sys.argv[2])
with open(f'cost100_{S0}.jsonl', 'w') as fh:
    for s in range(S0, S0 + C):
        rng = random.Random(55_000_000 + s)
        f = sample(N, rng); r, v0, _ = rng.choice(f)
        nb = defaultdict(set)
        for a, b, c in f:
            for x, y in ((a, b), (b, c), (c, a)): nb[x].add(y)
        deg = np.array([len(nb[v]) for v in range(N)])
        tri = sum(1 for a in nb for b in nb[a] if b > a for c in nb[a] & nb[b] if c > b)
        rec = dict(seed=s, tct=tct_bpv(f, r, v0), eb=eb_cost(clers(f, 0), 'cm').total() / N,
                   root_degree=len(nb[r]), sep_triangles=tri - len(f), max_degree=int(deg.max()),
                   degree_sd=float(deg.std()), degree3=int((deg == 3).sum()))
        rec.update(counts(f, r, v0))
        fh.write(json.dumps(rec) + '\n')
