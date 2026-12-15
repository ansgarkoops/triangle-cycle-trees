# lobe_tree.py  version 1  (2026-12-13)
"""For a multi-lobe graph and root: the deepest TC inside each lobe's core (vertices within `core` degrees of
its centre), its depth, and the level where each pair of those TCs part in the TC tree (depth of their last
common ancestor). Good root: all lobes deep, and they part early.
Usage: python lobe_tree.py lobes.pkl "lat,lon,...;..." r [r ...]   (or: rooted.pkl instead of r list)"""
import sys, pickle; sys.path.insert(0, '.')
import numpy as np
from collections import defaultdict
from tct_viz import analyse

def lobe_report(f, P, C, r, core=12):
    adj = defaultdict(set)
    for a, b, c in f: adj[a] |= {b, c}; adj[b] |= {a, c}; adj[c] |= {a, b}
    info = analyse(f, r, min(adj[r])); dep, par = info['tc_depth'], info['tc_parent']
    deep = []
    for k in range(len(C)):
        vs = [v for v in adj if v != r and P[v] @ C[k] > np.cos(np.radians(core))]
        ts = [info['vtc'][v] for v in vs]
        deep.append(max(ts, key=lambda t: dep[t]) if ts else None)
    def path(t):
        out = []
        while t is not None: out.append(t); t = par.get(t)
        return out
    paths = [set(path(t)) for t in deep]
    part = {}
    for i in range(len(C)):
        for j in range(i + 1, len(C)):
            com = paths[i] & paths[j]; part[(i, j)] = max(dep[t] for t in com) + 1 if com else 0
    return [dep[t] for t in deep], part, info

if __name__ == '__main__':
    f, P = pickle.load(open(sys.argv[1], 'rb'))
    L = np.array([[float(x) for x in s.split(',')] for s in sys.argv[2].split(';')])
    lat, lon = np.radians(L[:, 0]), np.radians(L[:, 1])
    C = np.c_[np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
    for r in map(int, sys.argv[3:]):
        d, part, _ = lobe_report(f, P, C, r)
        print(f'r={r}: lobe depths {d}, parting levels {part}', flush=True)
