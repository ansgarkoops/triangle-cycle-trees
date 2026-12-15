"""Sanity checks for one-layer tetrahedral shells (outer sphere P, inner sphere C)."""
import numpy as np, itertools, sys
from collections import Counter, defaultdict
from scipy.spatial import Delaunay, ConvexHull

def sphere_pts(n, r, rng, noise=0.0):
    x = rng.normal(size=(n, 3)); x /= np.linalg.norm(x, axis=1)[:, None]
    return x * (r + noise * rng.uniform(-1, 1, size=(n, 1)))

def make_shell(nP, nC, rng, rin=0.3):
    P = sphere_pts(nP, 1.0, rng); C = sphere_pts(nC, rin, rng)
    X = np.vstack([P, C]); D = Delaunay(X)
    outer = set(range(nP))
    tets = [tuple(sorted(t)) for t in D.simplices]
    return X, outer, tets

def check(nP, nC, seed):
    rng = np.random.default_rng(seed)
    X, outer, tets = make_shell(nP, nC, rng)
    typ = lambda t: sum(v in outer for v in t)
    cnt = Counter(typ(t) for t in tets)
    layer = [t for t in tets if 1 <= typ(t) <= 3]
    if set(np.unique(ConvexHull(X).simplices)) != outer:  # inner sphere pokes out: not a shell
        return None
    if cnt[4]:  # a (4,0) tet = Y-face/"terminal" situation; skip, not a pure shell
        return None
    # faces of the layer and how often each is used
    fc = Counter(f for t in layer for f in itertools.combinations(t, 3))
    free = Counter()
    for t in layer:
        free[(typ(t), sum(fc[f] == 1 for f in itertools.combinations(t, 3)))] += 1
    Pf = [f for f, k in fc.items() if k == 1 and all(v in outer for v in f)]
    Cf = [f for f, k in fc.items() if k == 1 and not any(v in outer for v in f)]
    assert len(Pf) == 2 * nP - 4 and len(Cf) == 2 * nC - 4
    Xc = cnt[2]
    assert len(layer) == 2 * nP + 2 * nC - 8 + Xc
    # mixed edges = faces of the in-layer dual M*:  nP + nC - 2 + X
    mixed = {e for t in layer for e in itertools.combinations(t, 2) if (e[0] in outer) != (e[1] in outer)}
    assert len(mixed) == nP + nC - 2 + Xc
    # link of each outer vertex p in the layer: disk, boundary = link_P(p), ring word
    for p in outer:
        tri = [tuple(v for v in t if v != p) for t in layer if p in t]
        ec = Counter(e for f in tri for e in itertools.combinations(sorted(f), 2))
        bd = {e for e, k in ec.items() if k == 1}
        assert all(a in outer and b in outer for a, b in bd)        # boundary = P-link only
        V = {v for f in tri for v in f}; E = set(ec)
        assert len(V) - len(E) + len(tri) == 1                      # Euler char of a disk
        # no chord of the P-link inside link(p)  (pocket condition)
        Pl = {v for v in V if v in outer}
        assert all(not (a in outer and b in outer) or (a, b) in bd for a, b in E)
    # around each P-edge pq: path of C-vertices from apex(f1) to apex(f2), consecutive = C-edges
    return dict(nP=nP, nC=nC, X=Xc, tets=len(layer), free=dict(free))

if __name__ == '__main__':
    ok = 0
    for s in range(int(sys.argv[1]) if len(sys.argv) > 1 else 40):
        for nP, nC in [(12, 8), (30, 20), (60, 60), (100, 40)]:
            r = check(nP, nC, s)
            if r: ok += 1; last = r
    print('passed', ok, 'shells; example', last)
