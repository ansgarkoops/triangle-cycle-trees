# routing_study.py  version 1.1  (2026-12-13: relative paths for the public release)
import os
import sys, random, math, json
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

def study(n, seed, n_src=40, n_tgt=50):
    rng = random.Random(seed)
    faces = [tuple(f) for f in sample(n, rng)]
    nb = defaultdict(set)
    for a, b, c in faces: nb[a] |= {b, c}; nb[b] |= {a, c}; nb[c] |= {a, b}
    r = rng.choice(sorted(nb)); v0 = next(iter(nb[r]))
    REC = {}; encode(faces, r, v0, REC=REC)
    par = {t: p for t, p, d, *_ in REC['tcs']}
    kids = defaultdict(list)
    for t, p, d, *_ in REC['tcs']:
        if p is not None: kids[p].append(t)
    vtc = {}
    for t, walk in REC['walks'].items():
        for v in walk: vtc.setdefault(v, t)
    dr = bfs(nb, r)
    ring = defaultdict(lambda: defaultdict(set)); fpos = defaultdict(dict); flen = defaultdict(int)
    for f, t, k in REC['faces']:
        a, b, c = f; ring[t][a] |= {b, c}; ring[t][b] |= {a, c}; ring[t][c] |= {a, b}
        i = flen[t]; flen[t] += 1
        for v in f:
            lo, hi = fpos[t].get(v, (i, i)); fpos[t][v] = (min(lo, i), max(hi, i))
    up = {v: min(w for w in ring[vtc[v]][v] if dr[w] == dr[v] - 1) for v in nb if v != r}

    # 1. address size: Ulam-Harris path (child index at each level) + position on the childside walk
    bits = []
    for v in nb:
        if v == r: continue
        t = vtc[v]; b = math.ceil(math.log2(max(2, len(REC['walks'][t]))))
        while par[t] is not None:
            b += math.ceil(math.log2(max(2, len(kids[par[t]])))); t = par[t]
        bits.append(b)

    # 2. stretch of the up-across-down route; 3. greedy crossing inside a TC using face positions only
    def chain(v):
        out = []
        while v != r: out.append((vtc[v], v)); v = up[v]
        return out
    def cyc(t, x, y):
        (a, b), (c, d), L = fpos[t][x], fpos[t][y], flen[t]
        if b >= c and d >= a: return 0
        g = min(abs(c - b), abs(a - d)); return min(g, L - g)
    def greedy(t, x, y):
        steps, cur, seen = 0, x, {x}
        while cur != y:
            nxt = min(ring[t][cur], key=lambda w: (w != y, cyc(t, w, y)))
            if nxt in seen: return None              # stuck in a loop
            seen.add(nxt); cur = nxt; steps += 1
        return steps
    rows, cross = [], []
    srcs = rng.sample([v for v in nb if v != r], n_src)
    for u in srcs:
        du = bfs(nb, u); cu = chain(u); au = {t: x for t, x in cu}
        for v in rng.sample([w for w in nb if w not in (r, u)], n_tgt):
            best, bestg = dr[u] + dr[v], dr[u] + dr[v]
            for t, y in [(t, y) for t, y in chain(v) if t in au]:
                x = au[t]; dx = bfs(ring[t], x)[y]; g = greedy(t, x, y)
                vert = (dr[u] - dr[x]) + (dr[v] - dr[y])
                best = min(best, vert + dx)
                if g is not None: bestg = min(bestg, vert + g)
                cross.append((dx, g))
            rows.append((du[v], best, bestg))
    return np.array(bits), np.array(rows, float), cross

res = {}
for n in (10000, 100000):
    B, R, C = [], [], []
    for seed in range(2):
        b, rows, cross = study(n, seed); B.append(b); R.append(rows); C += cross
    b = np.concatenate(B); R = np.vstack(R); d, best, bestg = R.T; s, sg = best / d, bestg / d
    ok = [g for dx, g in C if g is not None]; opt = [dx for dx, g in C if g is not None]
    res[n] = dict(addr_bits_mean=float(b.mean()), addr_bits_p99=float(np.percentile(b, 99)), addr_bits_max=int(b.max()), log2n=math.log2(n),
                  stretch_mean=float(s.mean()), stretch_median=float(np.median(s)), stretch_p90=float(np.percentile(s, 90)),
                  stretch_p99=float(np.percentile(s, 99)), stretch_max=float(s.max()),
                  greedy_stretch_mean=float(sg.mean()), greedy_stretch_p99=float(np.percentile(sg, 99)),
                  greedy_cross_fail=1 - len(ok) / len(C), greedy_cross_overhead=float(np.sum(ok) / max(1, np.sum(opt)) - 1))
    print(n, {k: round(v, 3) if isinstance(v, float) else v for k, v in res[n].items()}, flush=True)
json.dump(res, open('routing_study.json', 'w'), indent=1)
