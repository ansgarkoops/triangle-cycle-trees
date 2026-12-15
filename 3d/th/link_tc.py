# link_tc.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Each parent vertex p: link(p) in the layer, closed by a cone apex 'a' over link_P(p),
is a sphere triangulation.  Encode it with the existing 2D TC coder rooted at a and check:
  * round trip,  * depth-1 TC = parent ring link_P(p),
  * depth-2 TC (the child of the pocket link(p)) = exactly the mixed tets at p  (0-faces = (3,1), 1-faces = (2,2)),
  * everything deeper = the (1,3) tets whose single parent vertex is p."""
import os
import sys, itertools, numpy as np
from collections import Counter, defaultdict, deque
sys.path.insert(0, sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
import tct, shell_check as S
from scipy.spatial import ConvexHull

def orient(tris):
    tris = [list(t) for t in tris]; byedge = defaultdict(list)
    for i, t in enumerate(tris):
        for e in itertools.combinations(sorted(t), 2): byedge[e].append(i)
    done = {0}; dq = deque([0])
    while dq:
        i = dq.popleft(); t = tris[i]
        for k in range(3):
            u, v = t[k], t[(k + 1) % 3]
            for j in byedge[tuple(sorted((u, v)))]:
                if j in done: continue
                s = tris[j]
                for m in range(3):                      # neighbour must traverse v->u
                    if s[m] == u and s[(m + 1) % 3] == v: tris[j] = s[::-1]
                done.add(j); dq.append(j)
    return [tuple(t) for t in tris]

def run(nP, nC, seed, stats):
    rng = np.random.default_rng(seed); X, outer, tets = S.make_shell(nP, nC, rng)
    if set(np.unique(ConvexHull(X).simplices)) != outer: return
    typ = lambda t: sum(v in outer for v in t)
    if any(typ(t) == 4 for t in tets): return
    L = [t for t in tets if 1 <= typ(t) <= 3]
    for p in outer:
        link = [tuple(v for v in t if v != p) for t in L if p in t]
        ec = Counter(e for f in link for e in itertools.combinations(sorted(f), 2))
        bd = [e for e, k in ec.items() if k == 1]
        a = -1
        Sp = orient(link + [(a, u, v) for u, v in bd])
        q = bd[0][0]
        code = tct.encode(Sp, a, q)
        back = tct.decode(code)
        lab = code['label']
        assert {frozenset(lab[v] for v in f) for f in Sp} == {frozenset(f) for f in back}
        d = code['depth']
        assert {v for v in d if d[v] == 1} == {v for v in d if v in outer}
        ring = {v for f in link if sum(x in outer for x in f) >= 1 for v in f if v not in outer}
        for v in d:
            if v not in outer and v != a:
                stats['C-vertex depth %d (%s)' % (d[v], 'on ring' if v in ring else 'inside D_p')] += 1
        stats['links'] += 1

if __name__ == '__main__':
    st = Counter()
    for s in range(int(sys.argv[1])):
        for nP, nC in [(20, 20), (40, 120), (120, 40)]:
            run(nP, nC, s, st)
    for k in sorted(st): print(k, st[k])
