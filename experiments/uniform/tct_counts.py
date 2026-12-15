# tct_counts.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Per rooted triangulation: TCT depth, width, leaves and the relation counts X, Y, Z, A, B, C
summed over all TCs of the tree.
  Y  Y-chords;  Z  pairs of consecutive occurrences of one vertex on a childside walk;
  A  walk edges (k for a walk of k >= 3 occurrences, 1 for k = 2, 0 for k = 1);
  X  the remaining diagonals of the MOP M(T): (k - 3) - Y - Z for k >= 3, else 0;
  B  triangular cells with bubble bit 1 (pockets whose lining has length 3);
  C  pockets whose lining is longer than 3.
Checks: B + C = #TCs - 1 (every pocket holds one child TC) and X >= 0."""
import os
import sys
from collections import Counter, defaultdict
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../figures'))
import tct_rec

KEYS = ['depth', 'width', 'leaves', 'X', 'Y', 'Z', 'A', 'B', 'C']


def counts(faces, r, v0):
    R = tct_rec.encode(faces, r, v0)['rec']
    par = {t: p for t, p, d, k, deg in R['tcs']}
    dep = {t: d for t, p, d, k, deg in R['tcs']}
    has_kid = {p for p in par.values() if p is not None}
    lvl = Counter(dep.values())
    out = dict(depth=max(dep.values()), width=max(lvl.values()),
               leaves=sum(1 for t in par if t not in has_kid), X=0, Y=0, Z=0, A=0, B=0, C=0)
    ybytc = Counter()
    for tc, loop, oc, chords, cl in R['loops']:
        if len(loop) < 3: continue
        ybytc[tc] += len(chords)
        for c, kind in cl:
            if kind == 'P3': out['B'] += 1
            elif kind == 'P': out['C'] += 1
    for t, walk in R['walks'].items():
        k = len(walk)
        where = defaultdict(int)
        for v in walk: where[v] += 1
        z = sum(m - 1 for m in where.values())
        y = ybytc[t]
        out['Y'] += y; out['Z'] += z
        out['A'] += k if k >= 3 else (1 if k == 2 else 0)
        if k >= 3:
            x = (k - 3) - y - z
            assert x >= 0, ('negative X', t, k, y, z)
            out['X'] += x
    assert out['B'] + out['C'] == len(par) - 1, ('pocket count', out, len(par))
    return out
