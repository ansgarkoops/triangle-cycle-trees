"""Locality of edits, same root: fraction of the code (symbols) that survives verbatim."""
import random, numpy as np
from collections import Counter
from lazy_instr import encode_lazy_instr as enc
from locality import sym_reuse
from tct import third_map
from gen import sphere_hull, flip_mix

def insert_vertex(f, face, new):            # stack a vertex into a face
    a, b, c = face; g = [x for x in f if x != face]
    return g + [(a, b, new), (b, c, new), (c, a, new)]

def delete_deg3(f, v):                      # inverse: remove a degree-3 vertex
    inc = [x for x in f if v in x]
    if len(inc) != 3: return None
    x = inc[0]; i = x.index(v); a, b = x[(i + 1) % 3], x[(i + 2) % 3]
    rest = [y for y in f if v not in y]
    c = next(w for y in inc for w in y if w not in (v, a, b))
    return rest + [(a, b, c)]

def flip(f, a, b):
    T = third_map(f); c, d = T[(a, b)], T[(b, a)]
    if d in {w for x in f if c in x for w in x}: return None
    g = [x for x in f if not ({a, b} <= set(x))]
    return g + [(a, d, c), (b, c, d)]

rng = random.Random(8); nr = np.random.default_rng(8)
for kind in ('uniform', 'delaunay'):
    n = 3000; f = sphere_hull(n, nr)
    if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
    res = {k: [] for k in ('insert vertex', 'delete vertex (deg 3)', 'flip edge (delete + add)')}
    for _ in range(12):
        r, v0, _ = rng.choice(f); base = enc(f, r, v0)
        g = insert_vertex(f, rng.choice([x for x in f if r not in x]), 10 ** 6)
        res['insert vertex'].append(sym_reuse(base, enc(g, r, v0)))
        g2 = delete_deg3(g, 10 ** 6)       # delete it again from the stacked graph
        res['delete vertex (deg 3)'].append(sym_reuse(enc(g, r, v0), enc(g2, r, v0)))
        while True:
            x = rng.choice(f); a, b = x[0], x[1]
            if r in (a, b) or v0 in (a, b): continue
            h = flip(f, a, b)
            if h: break
        res['flip edge (delete + add)'].append(sym_reuse(base, enc(h, r, v0)))
    for k, v in res.items():
        v = sorted(v)
        print(f'{kind:8s} n={n} {k:26s}: code reused verbatim median {v[len(v)//2]:.1%}, worst {v[0]:.1%}')
