# run_coder.py  version 1.1  (2026-12-13: relative paths for the public release)
"""python3 run_coder.py MODE N COUNT SEED0  -> appends JSON lines to coder_runs.jsonl
MODE = flipK (sphere hull + K*n random flips, K=60 is the paper's benchmark) or ps (exact uniform).
Records TCT bits/vertex (paper's coder), Edgebreaker CM-sel bits/vertex, and the TCT depth."""
import os
import sys, json, time, random
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '.'))
from gen import sphere_hull, flip_mix
from ps_sampler import sample
from coder_bits import tct_bpv
from edgebreaker import clers
from eb2 import eb_cost
from tct_counts import counts
mode, N, C, S0 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
for s in range(S0, S0 + C):
    t0 = time.time(); seed = 7919 * N + s
    rng = random.Random(seed)
    if mode == 'ps':
        f = sample(N, rng)
    else:
        K = int(mode[4:]); f = flip_mix(sphere_hull(N, np.random.default_rng(seed)), K * N, rng)
    tg = time.time() - t0
    r, v0, _ = rng.choice(f)
    rec = dict(mode=mode, n=N, seed=s, tct=tct_bpv(f, r, v0), eb=eb_cost(clers(f, 0), 'cm').total() / N,
               depth=counts(f, r, v0)['depth'], gen_s=round(tg, 1), tot_s=round(time.time() - t0, 1))
    with open('coder_runs.jsonl', 'a') as fh: fh.write(json.dumps(rec) + '\n')
    print(rec, flush=True)
