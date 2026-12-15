# routing_open.py  version 1.2  (2026-12-13: relative paths for the public release)
#   (1) greedy crossing inside a TC with per-occurrence face positions (local, no TC words);
#   (2) stretch with k = 1..4 TCTs from different roots, routing on the best;
#   (3) rounds of a distributed construction: BFS levels, then TCs level by level, rings of one level in parallel)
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

class TCT:
    """one rooted TCT with what a router needs: rung up, ring adjacency per TC, face positions per occurrence"""
    def __init__(self, faces, nb, r):
        self.r = r
        REC = {}; encode(faces, r, next(iter(nb[r])), REC=REC)
        self.depth = {t: d for t, p, d, *_ in REC['tcs']}
        self.vtc = {}
        for t, walk in REC['walks'].items():
            for v in walk: self.vtc.setdefault(v, t)
        self.dr = bfs(nb, r)
        self.ring = defaultdict(lambda: defaultdict(set)); self.occ = defaultdict(lambda: defaultdict(list)); self.L = defaultdict(int)
        for f, t, k in REC['faces']:
            a, b, c = f; self.ring[t][a] |= {b, c}; self.ring[t][b] |= {a, c}; self.ring[t][c] |= {a, b}
            if k in '01':
                i = self.L[t]; self.L[t] += 1
                for v in f: self.occ[t][v].append(i)
        self.up = {v: min(w for w in self.ring[self.vtc[v]][v] if self.dr[w] == self.dr[v] - 1) for v in nb if v != r}
        self.REC = REC
    def chain(self, v):
        out = []
        while v != self.r: out.append((self.vtc[v], v)); v = self.up[v]
        return out
    def pdist(self, t, x, y):
        """cyclic distance between the nearest occurrences of x and y in the face order of t (0 = they share a face)"""
        L = self.L[t]; best = L
        for i in self.occ[t][x]:
            for j in self.occ[t][y]:
                g = abs(i - j); best = min(best, g, L - g)
        return best
    def greedy(self, t, x, y):
        cur, steps, seen = x, 0, {x}
        while cur != y:
            nxt = min(self.ring[t][cur], key=lambda w: (w != y, self.pdist(t, w, y), w))
            if nxt in seen: return None
            seen.add(nxt); cur = nxt; steps += 1
        return steps
    def route(self, u, v, how):
        """length of the best climb-cross-descend route; how = 'exact' (one pass over the word) or 'greedy' (positions only)"""
        cu = self.chain(u); au = {t: x for t, x in cu}; best = self.dr[u] + self.dr[v]; fail = 0
        for t, y in [(t, y) for t, y in self.chain(v) if t in au]:
            x = au[t]; vert = (self.dr[u] - self.dr[x]) + (self.dr[v] - self.dr[y])
            h = bfs(self.ring[t], x)[y] if how == 'exact' else self.greedy(t, x, y)
            if h is None: fail += 1; continue
            best = min(best, vert + h)
        return best, fail

def rounds(T, nb):
    """distributed construction: eccentricity of r rounds for BFS levels; then level by level, every TC of that
    level walks its ring once (rings of one level in parallel) to fix its word, its children's numbers and positions"""
    ecc = max(T.dr.values()); per_level = defaultdict(int)
    for t, d in T.depth.items(): per_level[d] = max(per_level[d], T.L[t])
    return ecc, sum(per_level.values())

out = {}
for n in (10000, 100000):
    rng = random.Random(5); faces = [tuple(f) for f in sample(n, rng)]
    nb = defaultdict(set)
    for a, b, c in faces: nb[a] |= {b, c}; nb[b] |= {a, c}; nb[c] |= {a, b}
    V = sorted(nb); roots = rng.sample(V, 4)
    Ts = [TCT(faces, nb, r) for r in roots]
    pairs = []; srcs = rng.sample(V, 40)
    for u in srcs:
        du = bfs(nb, u)
        for v in rng.sample(V, 50):
            if v != u and v not in roots and u not in roots: pairs.append((u, v, du[v]))
    res = {}
    # (1) greedy crossing on one tree
    ex, gr, fails, crossings = [], [], 0, 0
    for u, v, d in pairs:
        e, _ = Ts[0].route(u, v, 'exact'); g, f = Ts[0].route(u, v, 'greedy')
        ex.append(e / d); gr.append(g / d); fails += f
        crossings += len([1 for t, y in Ts[0].chain(v) if t in {tt for tt, _ in Ts[0].chain(u)}])
    res['greedy'] = dict(exact_mean=float(np.mean(ex)), greedy_mean=float(np.mean(gr)), greedy_p99=float(np.percentile(gr, 99)), crossing_fail_rate=fails / max(1, crossings))
    # (2) k trees
    for k in (1, 2, 3, 4):
        s = [min(T.route(u, v, 'exact')[0] for T in Ts[:k]) / d for u, v, d in pairs]
        res['k%d' % k] = dict(mean=float(np.mean(s)), median=float(np.median(s)), p99=float(np.percentile(s, 99)), max=float(np.max(s)), exact=float(np.mean(np.array(s) == 1)))
    # (3) rounds
    ecc, lab = rounds(Ts[0], nb)
    res['rounds'] = dict(bfs=ecc, labelling=lab, total=ecc + lab, sqrt_n=math.sqrt(n), max_ring=max(Ts[0].L.values()))
    out[n] = res
    print(n, json.dumps(res, indent=None, default=lambda x: round(x, 3)), flush=True)
json.dump(out, open('routing_open.json', 'w'), indent=1)
