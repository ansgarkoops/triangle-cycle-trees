# pick_root.py  version 1  (2026-12-12)
"""Pick a degree-4 root (and v0) for a triangulation so that the TC tree has two deep branches that split early.
Score of a split at TC t: (max depth reached below its second-deepest child) - depth(t), i.e. how far the
second branch goes on after the split. Prints the best candidates; writes the best as (faces, r, v0).
Usage: python pick_root.py faces.pkl out.pkl n_candidates [seed]"""
import sys, pickle, random, time; sys.path.insert(0, '.')
from collections import Counter, defaultdict
from tct_viz import analyse

def score(info):
    par, dep = info['tc_parent'], info['tc_depth']
    h = dict(dep)
    for t in sorted(dep, key=lambda t: -dep[t]):          # deepest first: max depth below each TC
        p = par.get(t)
        if p is not None and p in h: h[p] = max(h[p], h[t])
    kids = defaultdict(list)
    for t, p in par.items():
        if p is not None: kids[p].append(t)
    best = (-1, None, 0, 0, 0)
    for t, ks in kids.items():
        if len(ks) < 2: continue
        a, b = sorted((h[k] for k in ks), reverse=True)[:2]
        s = b - dep[t]
        if s > best[0]: best = (s, t, dep[t], a, b)
    return best, max(dep.values())

if __name__ == '__main__':
    f = pickle.load(open(sys.argv[1], 'rb')); out = sys.argv[2]; N = int(sys.argv[3])
    rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 0)
    deg = Counter(v for g in f for v in g)
    cand = rng.sample(sorted(v for v in deg if deg[v] == 4), N)
    res = []
    for r in cand:
        nb = sorted({v for g in f if r in g for v in g} - {r})
        v0 = nb[0]
        t = time.time(); info = analyse(f, r, v0)
        (s, tt, sd, a, b), D = score(info)
        res.append((s, r, v0, sd, a, b, D)); print(f'r={r} split at level {sd}, branches reach {a} and {b}, D={D}, score {s}  ({time.time()-t:.1f}s)', flush=True)
    res.sort(reverse=True); s, r, v0 = res[0][:3]
    print('best', res[:3])
    pickle.dump((f, r, v0), open(out, 'wb'))
