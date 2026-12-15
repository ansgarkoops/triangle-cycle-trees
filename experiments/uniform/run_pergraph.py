# run_pergraph.py  version 1.1  (2026-12-13: relative paths for the public release)
"""plantri N | python3 run_pergraph.py N -> pergraph_N.csv: one row per plantri triangulation,
rooted at its lowest-numbered vertex and that vertex's lowest-numbered neighbour."""
import os
import sys, csv, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from enum_tri import read_planar_code
from tct import third_map
from tct_counts import counts, KEYS
N = int(sys.argv[1]); t0 = time.time()
with open(f'pergraph_{N}.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['graph', 'n', 'root', 'v0', 'root degree'] + KEYS)
    for g, f in enumerate(read_planar_code(sys.stdin.buffer), 1):
        T = third_map(f)
        r, v0 = min(T)
        c = counts(f, r, v0)
        w.writerow([g, N, r, v0, sum(1 for (u, _) in T if u == r)] + [c[k] for k in KEYS])
print(N, g, f'{time.time()-t0:.1f}s')
