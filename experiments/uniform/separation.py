# separation.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Which graph property separates the all-root distributions? For G exactly uniform triangulations
(n = 255), root every vertex, then per variable: between-graph share of variance (eta^2) and the
correlation of the per-graph mean with candidate graph invariants."""
import os
import sys, json, random, time
import numpy as np
from collections import defaultdict
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from ps_sampler import sample
from tct_counts import counts, KEYS
G = int(sys.argv[1]); N = 255; rng = random.Random(11); t0 = time.time()
rows = []
for g in range(G):
    f = sample(N, rng)
    nb = defaultdict(set); first = {}
    for a, b, c in f:
        for x, y in ((a, b), (b, c), (c, a)): nb[x].add(y); first.setdefault(x, y)
    deg = np.array([len(nb[v]) for v in range(N)])
    tri = sum(1 for a in nb for b in nb[a] if b > a for c in nb[a] & nb[b] if c > b)
    per = [counts(f, v, first[v]) for v in range(N)]
    inv = dict(sep_triangles=tri - len(f), max_degree=int(deg.max()), degree_sd=float(deg.std()),
               degree3=int((deg == 3).sum()), diameter=max(p['depth'] for p in per),
               radius=min(p['depth'] for p in per))
    rows.append(dict(inv=inv, per={k: [p[k] for p in per] for k in KEYS}))
json.dump(rows, open('separation_raw.json', 'w'))
print(f'{G} graphs in {time.time()-t0:.0f}s')
INV = list(rows[0]['inv'])
print(f"{'variable':8s} {'eta2':>5s} " + ' '.join(f'{i:>14s}' for i in INV))
for k in KEYS:
    allv = np.concatenate([r['per'][k] for r in rows]); means = np.array([np.mean(r['per'][k]) for r in rows])
    eta2 = np.var(means) / np.var(allv)
    cors = [np.corrcoef(means, [r['inv'][i] for r in rows])[0, 1] for i in INV]
    print(f'{k:8s} {eta2:5.2f} ' + ' '.join(f'{c:14.2f}' for c in cors))
