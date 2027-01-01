# addr_variants.py  version 1.1  (2027-01-01): adds F, children ranked by subtree size (heavy child first), gamma-coded
# 1.0: compares TCT vertex-address encodings (same sampler and seeds as routing_study.py)
import os, sys, random, math, json
import numpy as np
from collections import defaultdict
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../uniform')); sys.setrecursionlimit(1000000)
from ps_sampler import sample
from tct_rec import encode
cl = lambda k: math.ceil(math.log2(k)) if k > 1 else 0           # fixed-width field for k choices
gam = lambda i: 2 * int(math.log2(i)) + 1                          # Elias gamma length of i >= 1

def study(n, seed):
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
    idx = {c: i + 1 for p, cs in kids.items() for i, c in enumerate(cs)}   # 1-based child index
    vtc = {}
    for t, walk in REC['walks'].items():
        for v in walk: vtc.setdefault(v, t)
    own = defaultdict(int)
    for v, t in vtc.items(): own[t] += 1
    size = {}
    for t in par: kids[t]
    def sz(t):
        if t not in size: size[t] = own[t] + sum(sz(c) for c in kids[t])
        return size[t]
    hidx = {c: i + 1 for p, cs in list(kids.items()) for i, c in enumerate(sorted(cs, key=lambda c: -sz(c)))}
    depth = {}
    def dep(t):
        if t not in depth: depth[t] = 1 if par[t] is None else dep(par[t]) + 1
        return depth[t]
    for t in par: dep(t)
    maxd = max(depth.values()); per_level = defaultdict(int)
    for t, d in depth.items(): per_level[d] += 1
    rank = {}; cnt = defaultdict(int)
    for t in sorted(par, key=lambda t: (depth[t], t)): cnt[depth[t]] += 1; rank[t] = cnt[depth[t]]
    ntc = len(par); maxw = max(len(w) for w in REC['walks'].values())
    out = defaultdict(list); branching = []
    for v in nb:
        if v == r: continue
        t = vtc[v]; W = len(REC['walks'][t]); pos = REC['walks'][t].index(v) + 1
        A = cl(max(2, W)); B = cl(W); G = gam(pos); H = gam(pos); levels = 0; br = 0
        u = t
        while par[u] is not None:
            k = len(kids[par[u]])
            A += cl(max(2, k)); B += cl(k); G += gam(idx[u]); H += gam(hidx[u]); levels += 1; br += k > 1
            u = par[u]
        out['A_paper'].append(A)                                   # as in routing_study.py: >= 1 bit per level
        out['B_skip_single'].append(B + cl(maxd + 1))              # 0 bits where only one child, + depth field
        out['C_gamma_selfdelim'].append(G + gam(depth[t]))         # parseable without the tree: depth, then gamma child indices, gamma position
        out['F_gamma_heavy_first'].append(H + gam(depth[t]))    # as C, but children numbered by subtree size, largest first
        out['D_level_rank'].append(cl(maxd + 1) + cl(per_level[depth[t]]) + cl(W))   # (depth, rank among TCs at that depth, position)
        out['E_global_tc'].append(cl(ntc) + cl(W))                 # (TC number, position): no structure
        branching.append((levels, br))
    lv = np.array(branching)
    return {k: np.array(v) for k, v in out.items()}, dict(levels_mean=float(lv[:, 0].mean()), branching_levels_mean=float(lv[:, 1].mean()), maxdepth=maxd, n_tc=ntc)

res = {}
for n in [int(a) for a in sys.argv[1:]] or [10000, 100000]:
    acc = defaultdict(list); info = []
    for seed in range(2):
        o, i = study(n, seed); info.append(i)
        for k, v in o.items(): acc[k].append(v)
    res[n] = {k: dict(mean=round(float(np.concatenate(v).mean()), 1), p99=round(float(np.percentile(np.concatenate(v), 99)), 1), max=int(np.concatenate(v).max())) for k, v in acc.items()}
    res[n]['log2n'] = round(math.log2(n), 1); res[n]['info'] = info
    print(n, json.dumps(res[n]), flush=True)
json.dump(res, open('addr_variants.json', 'w'), indent=1)
