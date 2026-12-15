"""Generators and validators for simplicial 3-spheres (tets = sorted 4-tuples of ints)."""
import random, itertools
from collections import defaultdict, deque
import numpy as np


def norm(tets):
    return sorted({tuple(sorted(t)) for t in tets})


def simplex4():
    return norm(itertools.combinations(range(5), 4))


def suspension(tris, n):
    """suspension of a triangulated 2-sphere with vertices 0..n-1; apexes n, n+1"""
    return norm([tuple(t) + (a,) for t in tris for a in (n, n + 1)])


def join_cycles(m, n):
    """C_m * C_n, a 3-sphere with m+n vertices and m*n tets"""
    return norm([(i, (i + 1) % m, m + j, m + (j + 1) % n) for i in range(m) for j in range(n)])


def cyclic4(n):
    """boundary of the cyclic 4-polytope C(n,4) (Gale evenness): neighbourly, n(n-3)/2 tets"""
    out = set()
    for i in range(n):
        for j in range(n):
            s = {i, (i + 1) % n, j, (j + 1) % n}
            if len(s) == 4: out.add(tuple(sorted(s)))
    return sorted(out)


def octahedron():
    return [(a, b, c) for a in (0, 1) for b in (2, 3) for c in (4, 5)], 6


def hull_sphere(n, rng):
    """random 2-sphere triangulation: convex hull of n random points on S^2"""
    from scipy.spatial import ConvexHull
    p = rng.normal(size=(n, 3)); p /= np.linalg.norm(p, axis=1)[:, None]
    return [tuple(int(x) for x in s) for s in ConvexHull(p).simplices], n


def stacked(n, rng):
    """stacked 3-sphere with n vertices: boundary of the 4-simplex + (n-5) random 1-4 moves"""
    tets = [list(t) for t in simplex4()]
    for v in range(5, n):
        i = rng.randrange(len(tets)); t = tets[i]
        tets[i] = [t[0], t[1], t[2], v]
        tets += [[t[0], t[1], t[3], v], [t[0], t[2], t[3], v], [t[1], t[2], t[3], v]]
    return norm(tets)


def cone_ball(tets, n):
    """cone the boundary of a triangulated 3-ball (vertices 0..n-1) to the new vertex n"""
    cnt = defaultdict(int)
    for t in tets:
        for f in itertools.combinations(sorted(t), 3): cnt[f] += 1
    return norm(list(tets) + [f + (n,) for f, c in cnt.items() if c == 1])


def delaunay_ball(n, rng):
    """Delaunay tetrahedralisation of n uniform points in the unit ball, coned to a 3-sphere"""
    from scipy.spatial import Delaunay
    p = rng.normal(size=(n, 3)); p /= np.linalg.norm(p, axis=1)[:, None]
    p *= rng.random(n)[:, None] ** (1 / 3)
    return cone_ball([tuple(int(x) for x in s) for s in Delaunay(p).simplices], n)


def grid(m):
    """Freudenthal (Kuhn) triangulation of an m x m x m cube grid (6 tets per cube), coned"""
    def vid(x, y, z): return (x * (m + 1) + y) * (m + 1) + z
    tets = []
    for x in range(m):
        for y in range(m):
            for z in range(m):
                for perm in itertools.permutations(range(3)):
                    c = [x, y, z]; t = [vid(*c)]
                    for ax in perm:
                        c[ax] += 1; t.append(vid(*c))
                    tets.append(tuple(t))
    return cone_ball(tets, (m + 1) ** 3)


class Flipper:
    """random bistellar 2-3 / 3-2 moves on a simplicial 3-manifold (keeps the PL type)"""
    def __init__(self, tets):
        self.T = []; self.pos = {}; self.ap = defaultdict(set); self.ec = defaultdict(int)
        for t in tets: self.add(tuple(sorted(t)))

    def add(self, t):
        assert t not in self.pos
        self.pos[t] = len(self.T); self.T.append(t)
        for i in range(4): self.ap[t[:i] + t[i + 1:]].add(t[i])
        for e in itertools.combinations(t, 2): self.ec[e] += 1

    def rem(self, t):
        i = self.pos.pop(t); last = self.T.pop()
        if last != t: self.T[i] = last; self.pos[last] = i
        for j in range(4):
            f = t[:j] + t[j + 1:]; self.ap[f].discard(t[j])
            if not self.ap[f]: del self.ap[f]
        for e in itertools.combinations(t, 2):
            self.ec[e] -= 1
            if not self.ec[e]: del self.ec[e]

    def flip23(self, rng):
        t = self.T[rng.randrange(len(self.T))]; i = rng.randrange(4)
        f = t[:i] + t[i + 1:]; d, e = sorted(self.ap[f])
        if (d, e) in self.ec: return False
        a, b, c = f
        self.rem(tuple(sorted((a, b, c, d)))); self.rem(tuple(sorted((a, b, c, e))))
        for u, v in ((a, b), (b, c), (a, c)): self.add(tuple(sorted((u, v, d, e))))
        return True

    def flip32(self, rng):
        t = self.T[rng.randrange(len(self.T))]
        d, e = rng.sample(t, 2); d, e = min(d, e), max(d, e)
        if self.ec[(d, e)] != 3: return False
        x, y = [v for v in t if v not in (d, e)]
        (z,) = self.ap[tuple(sorted((d, e, x)))] - {y}
        f = tuple(sorted((x, y, z)))
        if f in self.ap: return False
        for u, v in ((x, y), (y, z), (x, z)): self.rem(tuple(sorted((u, v, d, e))))
        self.add(tuple(sorted(f + (d,)))); self.add(tuple(sorted(f + (e,))))
        return True


def flipmix(n, rng, sweeps=20):
    """stacked sphere with n vertices, then sweeps*N random 2-3 / 3-2 proposals"""
    F = Flipper(stacked(n, rng)); done = 0
    for _ in range(sweeps * len(F.T)):
        done += F.flip23(rng) if rng.random() < 0.5 else F.flip32(rng)
    return sorted(F.T)


def check_manifold(tets):
    """closed simplicial 3-manifold test: every triangle in exactly two tets, every vertex link a
    connected closed surface of Euler characteristic 2.  Returns the number of vertices."""
    tets = norm(tets); assert len(tets) == len(set(tets))
    cnt = defaultdict(int); link = defaultdict(list)
    for t in tets:
        assert len(set(t)) == 4
        for i in range(4):
            f = t[:i] + t[i + 1:]; cnt[f] += 1; link[t[i]].append(f)
    assert all(c == 2 for c in cnt.values()), "triangle not in exactly two tets"
    for v, F in link.items():
        E = defaultdict(list); V = set()
        for f in F:
            V.update(f)
            for e in itertools.combinations(f, 2): E[e].append(f)
        assert all(len(x) == 2 for x in E.values()), "vertex link is not a closed surface"
        assert len(V) - len(E) + len(F) == 2, "vertex link is not a sphere"
        seen = {F[0]}; st = [F[0]]
        while st:
            f = st.pop()
            for e in itertools.combinations(f, 2):
                for g in E[e]:
                    if g not in seen: seen.add(g); st.append(g)
        assert len(seen) == len(F), "vertex link disconnected"
    nv = len(link); ne = len({e for t in tets for e in itertools.combinations(t, 2)})
    assert nv - ne + len(cnt) - len(tets) == 0
    return nv


def bfs_dist(tets, r):
    adj = defaultdict(set)
    for t in tets:
        for u in t: adj[u].update(t)
    d = {r: 0}; q = deque([r])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    return d


def family(name, n, seed):
    rng = random.Random(seed); nr = np.random.default_rng(seed)
    if name == 'delaunay': return delaunay_ball(n, nr)
    if name == 'stacked': return stacked(n, rng)
    if name == 'flipmix': return flipmix(n, rng)
    if name == 'grid': return grid(max(1, round(n ** (1 / 3)) - 1))
    if name == 'susp': return suspension(*hull_sphere(n - 2, nr))
    if name == 'join': return join_cycles(n // 2, n - n // 2)
    if name == 'cyclic': return cyclic4(n)
    raise ValueError(name)


if __name__ == '__main__':
    for nm, n in (('delaunay', 300), ('stacked', 300), ('flipmix', 200), ('grid', 216), ('susp', 100),
                  ('join', 20), ('cyclic', 15)):
        T = family(nm, n, 1); print(nm, 'n =', check_manifold(T), 'tets =', len(T))
    print('simplex4', check_manifold(simplex4()))
