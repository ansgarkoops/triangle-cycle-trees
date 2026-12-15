"""How much of the TC decomposition / code survives (a) a re-root, (b) local edits."""
import random, numpy as np
from collections import Counter
from lazy_instr import encode_lazy_instr as enc
from tct import third_map
from gen import sphere_hull, flip_mix

def regions_of(f, r, v0):
    c = enc(f, r, v0); return c, set(c['regions'])

def shared(a, b):
    """fraction of B's regions (as face sets) already present in A, weighted by faces"""
    tot = sum(len(x) for x in b); same = sum(len(x) for x in b if x in a)
    return same / tot

def prefix_same(s1, s2):
    k = 0
    for x, y in zip(s1, s2):
        if x != y: break
        k += 1
    return k / max(len(s1), len(s2))

rng = random.Random(11); nr = np.random.default_rng(11)
for kind in ('uniform', 'delaunay'):
    n = 3000; f = sphere_hull(n, nr)
    if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
    T = third_map(f)
    res = Counter(); cnt = Counter()
    for _ in range(10):
        r, v0 = rng.choice(list(T))
        c0, R0 = regions_of(f, r, v0)
        # (1) rotate the root edge at the same root
        v1 = T[(r, v0)]
        c1, R1 = regions_of(f, r, v1)
        res['same root, next edge: faces in unchanged TCs'] += shared(R0, R1)
        # (2) root moved to a neighbour
        c2, R2 = regions_of(f, v0, r)
        same_depth = sum(1 for v in c0['depth'] if c0['depth'][v] == c2['depth'][v]) / n
        res['neighbour root: vertices with unchanged depth'] += same_depth
        res['neighbour root: faces in unchanged TCs'] += shared(R0, R2)
        cnt['x'] += 1
    for k in res: print(f'{kind:8s} n={n}  {k}: {res[k]/cnt["x"]:.1%}')

def slices(c):
    st = [m[1] for m in c['region_meta']] + [len(c['syms'])]
    regs = c['regions'][1:]          # regions[0] = root TC (no symbols)
    return {regs[i]: tuple(map(str, c['syms'][st[i]:st[i + 1]])) for i in range(len(regs))}

def sym_reuse(ca, cb):
    """fraction of B's symbols lying in regions whose faces AND symbol string also occur in A"""
    A, B = slices(ca), slices(cb)
    tot = sum(len(s) for s in B.values()); same = sum(len(s) for k, s in B.items() if A.get(k) == s)
    return same / max(tot, 1)

print('--- symbol level')
for kind in ('uniform', 'delaunay'):
    n = 3000; f = sphere_hull(n, nr)
    if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
    T = third_map(f); a = b = 0
    for _ in range(10):
        r, v0 = rng.choice(list(T))
        c0 = enc(f, r, v0); c1 = enc(f, r, T[(r, v0)]); c2 = enc(f, v0, r)
        a += sym_reuse(c0, c1); b += sym_reuse(c0, c2)
    print(f'{kind:8s} symbols reusable verbatim: same root next edge {a/10:.1%}, neighbour root {b/10:.1%}')
