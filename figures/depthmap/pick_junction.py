# pick_junction.py  version 3  (2026-12-13)
"""Score degree-4 roots (no diagonal between its 4 neighbours, each neighbour of degree >= 7 so no corner of the
frame is left nearly empty) near the poles of a tripod graph, where the three
waists meet. Deep branches: TCs reaching at least 70% of the deepest level. Score: the earliest level at
which three different TCs each still lead to a deep branch (lower is better). Writes the best (faces, r, v0).
Usage: python pick_junction.py tripod.pkl out.pkl [n_candidates]"""
import sys, pickle, time; sys.path.insert(0, '.')
import numpy as np
from collections import Counter, defaultdict
from tct_viz import analyse

def deep_split(info, frac=0.7, k=3):
    par, dep = info['tc_parent'], info['tc_depth']; D = max(dep.values()); H = round(frac * D)
    h = dict(dep)
    for t in sorted(dep, key=lambda t: -dep[t]):
        p = par.get(t)
        if p is not None and p in h: h[p] = max(h[p], h[t])
    for L in range(1, D + 1):
        m = sum(1 for t in dep if dep[t] == L and h[t] >= H)
        if m >= k: return L, D, H, sorted((h[t] for t in dep if dep[t] == L and h[t] >= H), reverse=True)
    return 99, D, H, []

if __name__ == '__main__':
    f, P = pickle.load(open(sys.argv[1], 'rb')); N = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    adj = defaultdict(set)
    for a, b, c in f: adj[a] |= {b, c}; adj[b] |= {a, c}; adj[c] |= {a, b}
    chordless = lambda r: all(len(adj[x] & adj[r]) == 2 for x in adj[r])
    cand = sorted((v for v in adj if len(adj[v]) == 4 and chordless(v) and min(len(adj[x]) for x in adj[v]) >= 7), key=lambda v: -abs(P[v, 2]))[:N]
    res = []
    for r in cand:
        v0 = min(adj[r]); t = time.time(); info = analyse(f, r, v0)
        L, D, H, hs = deep_split(info); res.append((L, -min(hs[:3]) if hs else 0, r, v0))
        print(f'r={r} z={P[r, 2]:+.3f}: three deep branches (>= level {H}) apart from level {L}, reaching {hs[:4]}, D={D} ({time.time() - t:.0f}s)', flush=True)
    res.sort(); print('best', res[0])
    pickle.dump((f, res[0][2], res[0][3]), open(sys.argv[2], 'wb'))
