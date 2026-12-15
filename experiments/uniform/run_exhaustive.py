# run_exhaustive.py  version 1.1  (2026-12-13: relative paths for the public release)
"""plantri N | python3 run_exhaustive.py N  -> counts.json entries for every dart, both orientations."""
import os
import sys, json, time
from collections import Counter
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from enum_tri import read_planar_code
from tct import third_map
from test_all import mirror
from tct_counts import counts, KEYS
N = int(sys.argv[1]); H = {k: Counter() for k in KEYS}; g = runs = 0; t0 = time.time()
for f in read_planar_code(sys.stdin.buffer):
    g += 1
    for h in (f, mirror(f)):
        for (r, v0) in third_map(h):
            c = counts(h, r, v0); runs += 1
            for k in KEYS: H[k][c[k]] += 1
json.dump(dict(n=N, graphs=g, runs=runs, hist={k: dict(H[k]) for k in KEYS}), open(f'exh_{N}.json', 'w'))
print(N, g, 'graphs', runs, 'rooted runs', f'{time.time()-t0:.0f}s')
