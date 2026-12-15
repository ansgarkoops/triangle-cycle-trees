"""Check: P-type adjacencies of the in-layer dual form P* (subdivided by (2,2) tets), C-type form C*."""
import numpy as np, itertools, sys
from collections import Counter, defaultdict
import shell_check as S
from scipy.spatial import ConvexHull

def run(nP, nC, seed):
    rng = np.random.default_rng(seed); X, outer, tets = S.make_shell(nP, nC, rng)
    if set(np.unique(ConvexHull(X).simplices)) != outer: return None
    typ = lambda t: sum(v in outer for v in t)
    if any(typ(t) == 4 for t in tets): return None
    L = [t for t in tets if 1 <= typ(t) <= 3]
    byface = defaultdict(list)
    for i, t in enumerate(L):
        for f in itertools.combinations(t, 3): byface[f].append(i)
    for side in (3, 1):                      # 3 = P-side, 1 = C-side
        k = 2 if side == 3 else 1            # P-type faces have 2 outer vertices
        adj = defaultdict(set)
        for f, ts in byface.items():
            if len(ts) == 2 and sum(v in outer for v in f) == k:
                a, b = ts; adj[a].add(b); adj[b].add(a)
        for i, t in enumerate(L):
            want = 3 if typ(t) == side else (2 if typ(t) == 2 else 0)
            assert len(adj[i]) == want
        # walk each chain from a branch tet: it must end at a branch tet sharing exactly the
        # 2 boundary vertices of the chain (a P-edge resp. C-edge) -> chains = edges of P* / C*
        branch = [i for i, t in enumerate(L) if typ(t) == side]
        chains = 0
        for a in branch:
            for b in adj[a]:
                prev, cur = a, b
                while typ(L[cur]) == 2:
                    nxt = [x for x in adj[cur] if x != prev]; prev, cur = cur, nxt[0]
                sv = lambda t: {v for v in t if (v in outer) == (side == 3)}
                assert len(sv(L[a]) & sv(L[cur])) == 2
                chains += 1
        nside = nP if side == 3 else nC
        assert chains // 2 == 3 * nside - 6       # = number of P-edges (C-edges)
    return sum(typ(t) == 2 for t in L)

if __name__ == '__main__':
    xs = defaultdict(list)
    for s in range(int(sys.argv[1])):
        for nP, nC in [(30, 30), (100, 40)]:
            x = run(nP, nC, s)
            if x is not None: xs[(nP, nC)].append(x)
    for k, v in xs.items(): print(k, 'shells', len(v), 'X range', min(v), max(v))
