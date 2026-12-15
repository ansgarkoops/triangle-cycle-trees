# pair_bound.py  version 1.1  (2026-12-13: relative paths for the public release)
import os
import sys, random, time, json
import numpy as np
from collections import defaultdict, deque
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../uniform')); sys.setrecursionlimit(1000000)
from ps_sampler import sample
from tct_rec import encode

def bfs(adj, s):
    d = {s: 0}; q = deque([s])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    return d

def run(n, seed, n_src=50, n_tgt=40):
    rng = random.Random(seed)
    faces = [tuple(f) for f in sample(n, rng)]
    nb = defaultdict(set)
    for a, b, c in faces: nb[a] |= {b, c}; nb[b] |= {a, c}; nb[c] |= {a, b}
    r = rng.choice(sorted(nb)); v0 = next(iter(nb[r]))
    REC = {}; encode(faces, r, v0, REC=REC)
    par = {t: p for t, p, d, *_ in REC['tcs']}
    vtc = {r: None}
    for t, walk in REC['walks'].items():
        for v in walk: vtc.setdefault(v, t)
    ring = defaultdict(lambda: defaultdict(set)); up = {}
    dr = bfs(nb, r)
    for f, t, k in REC['faces']:
        a, b, c = f
        ring[t][a] |= {b, c}; ring[t][b] |= {a, c}; ring[t][c] |= {a, b}
    # one rung up for every vertex: a neighbour one level closer to r inside the TC that introduced it
    for v in nb:
        if v == r: continue
        t = vtc[v]
        up[v] = min(w for w in ring[t][v] if dr[w] == dr[v] - 1)
    def chain(v):                       # (TC, landing vertex) from v's own TC up to the root TC
        out = []
        while v != r:
            out.append((vtc[v], v)); v = up[v]
        return out
    rows = []
    srcs = rng.sample([v for v in nb if v != r], n_src)
    for u in srcs:
        du = bfs(nb, u); cu = chain(u); au = {t: x for t, x in cu}
        for v in rng.sample([w for w in nb if w not in (r, u)], n_tgt):
            cv = chain(v)
            common = [(t, y) for t, y in cv if t in au]
            best = dr[u] + dr[v]                                   # via the root
            split = common[0][0] if common else None
            for t, y in common:
                x = au[t]; dx = bfs(ring[t], x)
                best = min(best, (dr[u] - dr[x]) + dx[y] + (dr[v] - dr[y]))
            kind = 'same' if split in (vtc[u], vtc[v]) else 'pockets'
            rows.append((du[v], best, kind, dr[u], dr[v]))
    return rows, max(dr.values())

out = {}
for n in (1000, 3000, 10000, 30000, 100000):
    t0 = time.time(); rows = []; Ds = []
    for seed in range(4 if n < 100000 else 2):
        rr, D = run(n, seed); rows += rr; Ds.append(D)
    d = np.array([x[0] for x in rows]); b = np.array([x[1] for x in rows]); k = np.array([x[2] for x in rows])
    e = b - d
    out[n] = dict(pairs=len(d), depth=float(np.mean(Ds)), dist=float(d.mean()), bound=float(b.mean()), err=float(e.mean()),
                  rel=float((e / np.maximum(d, 1)).mean()), exact=float((e == 0).mean()), maxerr=int(e.max()),
                  err_pockets=float(e[k == 'pockets'].mean()), err_same=float(e[k == 'same'].mean()) if (k == 'same').any() else None,
                  share_same=float((k == 'same').mean()))
    print(n, {a: round(v, 3) if isinstance(v, float) else v for a, v in out[n].items()}, '%.0fs' % (time.time() - t0), flush=True)
json.dump(out, open('pair_bound.json', 'w'), indent=1)
