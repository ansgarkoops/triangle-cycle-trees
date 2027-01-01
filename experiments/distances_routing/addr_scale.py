# addr_scale.py  version 1.1  (2027-01-01): adds children ranked by lining length (known as soon as the parent is decoded)
# 1.0: address length against n, and how often sibling sizes tie
import os, sys, random, math, json
import numpy as np
from collections import defaultdict
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../uniform')); sys.setrecursionlimit(1000000)
from ps_sampler import sample
from tct_rec import encode
cl = lambda k: math.ceil(math.log2(k)) if k > 1 else 0
gam = lambda i: 2 * int(math.log2(i)) + 1
def study(n, seed):
    rng = random.Random(seed)
    faces = [tuple(f) for f in sample(n, rng)]
    nb = defaultdict(set)
    for a, b, c in faces: nb[a] |= {b, c}; nb[b] |= {a, c}; nb[c] |= {a, b}
    r = rng.choice(sorted(nb)); v0 = next(iter(nb[r]))
    REC = {}; encode(faces, r, v0, REC=REC)
    par = {t: p for t, p, d, *_ in REC['tcs']}
    lin = {t: x[3] for x in REC['tcs'] for t in [x[0]]}
    kids = defaultdict(list)
    for t, p, d, *_ in REC['tcs']:
        if p is not None: kids[p].append(t)
    for t in par: kids[t]
    vtc = {}
    for t, walk in REC['walks'].items():
        for v in walk: vtc.setdefault(v, t)
    own = defaultdict(int)
    for v, t in vtc.items(): own[t] += 1
    size = {}
    def sz(t):
        if t not in size: size[t] = own[t] + sum(sz(c) for c in kids[t])
        return size[t]
    order = {p: sorted(cs, key=lambda c: -sz(c)) for p, cs in list(kids.items())}
    hidx = {c: i + 1 for p, cs in order.items() for i, c in enumerate(cs)}
    lidx = {c: i + 1 for p, cs in list(kids.items()) for i, c in enumerate(sorted(cs, key=lambda c: -lin[c]))}
    br = [p for p, cs in order.items() if len(cs) > 1]
    tie_top = sum(1 for p in br if sz(order[p][0]) == sz(order[p][1]))          # tie decides who gets number 1
    tie_any = sum(1 for p in br if len({sz(c) for c in order[p]}) < len(order[p]))
    depth = {}
    def dep(t):
        if t not in depth: depth[t] = 1 if par[t] is None else dep(par[t]) + 1
        return depth[t]
    A, F, D, Lq = [], [], [], []
    for v in nb:
        if v == r: continue
        t = vtc[v]; W = len(REC['walks'][t]); pos = REC['walks'][t].index(v) + 1
        a = cl(max(2, W)); f = gam(pos) + gam(dep(t)); l = f; u = t
        while par[u] is not None:
            a += cl(max(2, len(kids[par[u]]))); f += gam(hidx[u]); l += gam(lidx[u]); u = par[u]
        A.append(a); F.append(f); D.append(dep(t)); Lq.append(l)
    return A, F, D, tie_top, tie_any, len(br), Lq
res = {}
for n in [int(a) for a in sys.argv[1:]]:
    A, F, D, L = [], [], [], []; tt = ta = nb_ = 0
    for seed in range(2):
        a, f, d, t1, t2, b, l = study(n, seed); L += l; A += a; F += f; D += d; tt += t1; ta += t2; nb_ += b
    res[n] = dict(log2n=round(math.log2(n), 1), paper_mean=round(np.mean(A), 1), paper_max=int(max(A)), heavy_mean=round(np.mean(F), 1), heavy_max=int(max(F)), lining_mean=round(np.mean(L), 1), lining_max=int(max(L)),
                  depth_mean=round(np.mean(D), 1), depth_max=int(max(D)), ties_for_first=f'{tt}/{nb_}', ties_any=f'{ta}/{nb_}')
    print(n, res[n], flush=True)
json.dump(res, open('addr_scale.json', 'w'), indent=1)
