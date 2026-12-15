# switch_walk.py  version 1.0  (2026-12-08: depth = distance check; walking along a childside vs switching sides vs true distance)
import random, sys, json
from collections import deque, defaultdict
import numpy as np
from tct_rec import encode
from gen import sphere_hull, flip_mix

def bfs(adj, s):
    d = {s: 0}; q = deque([s])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    return d

def adjacency(faces):
    A = defaultdict(set)
    for a, b, c in faces:
        A[a] |= {b, c}; A[b] |= {a, c}; A[c] |= {a, b}
    return A

def study(faces, r, v0, out):
    REC = {}; encode(faces, r, v0, REC=REC)
    G = adjacency(faces); dr = bfs(G, r)
    # depth = distance: the vertices a TC introduces (its childside) sit at distance = its depth
    depth = {t: d for t, par, d, *_ in REC['tcs']}
    for t, walk in REC['walks'].items():
        for v in walk:
            out['depth_checks'] += 1; out['depth_bad'] += dr[v] != depth[t]
    tcf = defaultdict(list)
    for f, t, k in REC['faces']:
        if k in '01': tcf[t].append(f)
    for t, walk in REC['walks'].items():
        K = len(walk)
        if K < 2: continue                      # a wheel: one occurrence
        ring = adjacency(tcf[t])
        occ = defaultdict(list)
        for i, v in enumerate(walk): occ[v].append(i)
        vs = list(occ)
        for a in range(len(vs)):
            u = vs[a]; dR = bfs(ring, u); dG = bfs(G, u)
            for b in range(a + 1, len(vs)):
                w = vs[b]
                naive = min(min(abs(i - j), K - abs(i - j)) for i in occ[u] for j in occ[w])
                out['rows'].append((K, naive, dR[w], dG[w]))

out = {'depth_checks': 0, 'depth_bad': 0, 'rows': []}
rng = np.random.default_rng(7); prng = random.Random(7)
for n in (200, 1000):
    for s in range(6):
        f = sphere_hull(n, rng)
        for kind in ('delaunay', 'uniform'):
            ff = f if kind == 'delaunay' else flip_mix(f, 30 * n, prng)
            a, b, c = ff[0]
            study(ff, a, b, out)
R = np.array(out['rows'])
print('depth = distance checked on', out['depth_checks'], 'occurrences; failures:', out['depth_bad'])
K, nv, ri, tr = R.T
print('pairs:', len(R))
print('gain naive - ring: mean %.3f  max %d  share with gain>0 %.3f' % ((nv - ri).mean(), (nv - ri).max(), ((nv - ri) > 0).mean()))
print('gap ring - true:   mean %.3f  max %d  share exact %.3f' % ((ri - tr).mean(), (ri - tr).max(), (ri == tr).mean()))
print('mean ratio ring/naive %.3f, true/naive %.3f' % ((ri / nv).mean(), (tr / nv).mean()))
for lo, hi in ((2, 6), (6, 12), (12, 24), (24, 48), (48, 96), (96, 10**6)):
    m = (K >= lo) & (K < hi)
    if m.sum():
        print('K %3d-%-6d pairs %7d  naive %.2f  ring %.2f  true %.2f  max gain %d  max naive %d max ring %d' % (
            lo, hi, m.sum(), nv[m].mean(), ri[m].mean(), tr[m].mean(), (nv - ri)[m].max(), nv[m].max(), ri[m].max()))
json.dump(R.tolist(), open('/tmp/switch_rows.json', 'w'))
