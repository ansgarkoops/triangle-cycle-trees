"""Streaming re-root: for root r -> neighbour r', every face that the NEW encoding emits at
new depth k was already emitted by the OLD encoding at old depth <= k+1 (window claim)."""
import random, numpy as np
from lazy_instr import encode_lazy_instr as enc
from tct import third_map
from gen import sphere_hull, flip_mix, stacked

def face_depth(c):
    d = {}
    deps = [1] + [m[0] for m in c['region_meta']]           # root TC depth 1
    for reg, dep in zip(c['regions'], deps):
        for f in reg: d[f] = dep
    return d

rng = random.Random(3); nr = np.random.default_rng(3)
for kind in ('uniform', 'delaunay', 'stacked'):
    n = 3000; f = sphere_hull(n, nr)
    if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
    if kind == 'stacked': f = stacked(n, rng)
    T = third_map(f); worst = -9; win = 0
    for _ in range(10):
        r, v0 = rng.choice(list(T))
        a = enc(f, r, v0); b = enc(f, v0, r)           # new root = neighbour v0
        da, db = face_depth(a), face_depth(b)
        worst = max(worst, max(da[x] - db[x] for x in db))
        # memory of a 3-layer window, as a fraction of n
        depth = a['depth']; L = {}
        for v, k in depth.items(): L[k] = L.get(k, 0) + 1
        win = max(win, max(sum(L.get(k + i, 0) for i in (-1, 0, 1)) for k in L) / n)
    print(f'{kind:8s} n={n}: max(old face depth - new face depth) = {worst} (claim: <= 1); '
          f'largest 3-layer window = {win:.1%} of vertices')
