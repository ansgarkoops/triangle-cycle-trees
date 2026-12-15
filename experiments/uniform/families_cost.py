# families_cost.py  version 1.1  (2026-12-13: relative paths for the public release)
"""TCT coder cost (bits/vertex) at n = 100 for the extreme and structured families, as markers for the histogram."""
import os
import sys, json, math, random
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '.'))
from ps_sampler import check
from coder_bits import tct_bpv
from gen import sphere_hull, stacked


def random_mop(vs, rng):
    """random triangulation of the polygon vs (CCW); triangles keep CCW order"""
    out = []
    def split(lo, hi):
        if hi - lo < 2: return
        k = rng.randrange(lo + 1, hi); out.append((vs[lo], vs[k], vs[hi])); split(lo, k); split(k, hi)
    split(0, len(vs) - 1)
    return out


def with_root(tris, ring, n):
    f = list(tris) + [(ring[(i + 1) % len(ring)], ring[i], 0) for i in range(len(ring))]
    check(f, n); return f


def flat(n, rng):
    ring = list(range(1, n)); return with_root(random_mop(ring, rng), ring, n)


def bushy(n, rng):                       # n odd
    m = (n + 1) // 2; ring = list(range(1, m + 1)); tris = []; v = m + 1
    for a, b, c in random_mop(ring, rng):
        tris += [(a, b, v), (b, c, v), (c, a, v)]; v += 1
    return with_root(tris, ring, n)


def deep(n):                             # n = 3k + 1: k nested triangles, innermost one a face
    k = (n - 1) // 3; L = [[3 * j + 1, 3 * j + 2, 3 * j + 3] for j in range(k)]; tris = []
    for A, B in zip(L, L[1:]):           # antiprism ring, CCW as in extremes.py
        for i in range(3):
            tris.append((A[i], A[(i + 1) % 3], B[i])); tris.append((A[(i + 1) % 3], B[(i + 1) % 3], B[i]))
    tris.append(tuple(L[-1]))
    return with_root(tris, L[0], n)


rng = random.Random(5); out = {}
out['flat'] = [tct_bpv(flat(100, rng), 0, 1) for _ in range(5)]
out['bushy (n = 99)'] = [tct_bpv(bushy(99, rng), 0, 1) for _ in range(5)]
out['deep'] = [tct_bpv(deep(100), 0, 1)]
st, hu = [], []
for s in range(10):
    f = stacked(100, random.Random(s)); r, v0, _ = random.Random(s).choice(f); st.append(tct_bpv(f, r, v0))
    f = sphere_hull(100, np.random.default_rng(s)); r, v0, _ = random.Random(s).choice(f); hu.append(tct_bpv(f, r, v0))
out['stacked'] = st; out['Delaunay-like'] = hu
json.dump(out, open('families100.json', 'w'))
for k, v in out.items(): print(f'{k:16s} mean {np.mean(v):.3f}  range {min(v):.3f}-{max(v):.3f}')
