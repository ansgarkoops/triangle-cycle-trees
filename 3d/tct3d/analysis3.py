"""Canonical layer structure of a simplicial 3-manifold with root r (independent of the coder).

level k region  = tetrahedra all of whose vertices have distance >= k from r
pocket          = strong component (adjacency through shared triangles) of the level-k region
lining of Q     = triangles with one side in Q and the other side not  (all three vertices at distance k)
shell of Q      = tetrahedra of Q with a vertex at distance k
"""
import itertools
from collections import defaultdict, Counter
from gen3 import bfs_dist


class UF:
    def __init__(self): self.p = {}
    def find(self, x):
        p = self.p; r = x
        while p.setdefault(r, r) != r: r = p[r]
        while p[x] != r: p[x], x = r, p[x]
        return r
    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b: self.p[a] = b


def surface_stats(tris):
    """Euler characteristic, components and manifoldness of a set of triangles"""
    E = defaultdict(list); V = defaultdict(list)
    for f in tris:
        for e in itertools.combinations(f, 2): E[e].append(f)
        for v in f: V[v].append(f)
    chi = len(V) - len(E) + len(tris)
    uf = UF(); ufv = UF()
    for e, fs in E.items():
        for f in fs[1:]: uf.union(fs[0], f)
    for v, fs in V.items():
        for f in fs[1:]: ufv.union(fs[0], f)
    ecomp = len({uf.find(f) for f in tris}); vcomp = len({ufv.find(f) for f in tris})
    edge_mfd = all(len(fs) == 2 for fs in E.values())
    odd = sum(len(fs) % 2 for fs in E.values())
    pinch_e = sum(len(fs) > 2 for fs in E.values())
    pinch_v = 0
    for v, fs in V.items():            # the triangles at v must form one fan-cycle
        u2 = UF()
        for f in fs:
            a, b = [x for x in f if x != v]; u2.union(a, b)
        if len({u2.find(x) for f in fs for x in f if x != v}) > 1: pinch_v += 1
    mfd = edge_mfd and pinch_v == 0
    genus = (2 - chi) // 2 if mfd and ecomp == 1 else None
    return dict(F=len(tris), E=len(E), V=len(V), chi=chi, edge_comp=ecomp, vertex_comp=vcomp, manifold=mfd,
                pinch_edges=pinch_e, pinch_vertices=pinch_v, genus=genus, odd_edges=odd)


def pockets(tets, r):
    """returns (dist, list of dict(level, pockets=[dict(tets=..., shell=..., lining stats...)]))"""
    tets = [tuple(sorted(t)) for t in tets]
    dist = bfs_dist(tets, r)
    md = [min(dist[v] for v in t) for t in tets]
    assert all(max(dist[v] for v in t) - m <= 1 for t, m in zip(tets, md))
    side = defaultdict(list)
    for i, t in enumerate(tets):
        for j in range(4): side[t[:j] + t[j + 1:]].append(i)
    bylev = defaultdict(list)
    for i, m in enumerate(md): bylev[m].append(i)
    lin = defaultdict(list)                       # level k -> (triangle, tet index inside)
    for f, (i, j) in side.items():
        if md[i] != md[j]:
            assert abs(md[i] - md[j]) == 1
            k = max(md[i], md[j]); assert all(dist[v] == k for v in f)
            lin[k].append((f, i if md[i] == k else j))
    uf = UF(); out = []; size = Counter()
    for k in sorted(bylev, reverse=True):
        for i in bylev[k]:
            t = tets[i]
            for j in range(4):
                for o in side[t[:j] + t[j + 1:]]:
                    if o != i and md[o] >= k: uf.union(i, o)
        if k == 0: break
        groups = defaultdict(list)
        for f, i in lin[k]: groups[uf.find(i)].append(f)
        shell = Counter(uf.find(i) for i in bylev[k])
        assert set(shell) == set(groups), "a shell without lining (or the converse)"
        ps = []
        for root, fs in groups.items():
            s = surface_stats(fs); s['root'] = root; s['shell'] = shell[root]; s['level'] = k; ps.append(s)
        out.append(dict(level=k, pockets=ps, find={f: uf.find(i) for f, i in lin[k]}))
    return dist, out[::-1]


def summary(tets, r):
    dist, lv = pockets(tets, r)
    c = Counter()
    for L in lv:
        for p in L['pockets']:
            c['pockets'] += 1
            if p['genus'] is None: c['pinched lining'] += 1
            elif p['genus'] == 0: c['sphere lining'] += 1
            else: c['genus>=1 lining'] += 1; c['max genus'] = max(c['max genus'], p['genus'])
            assert p['vertex_comp'] == 1, "lining of a pocket is disconnected (impossible in a 3-sphere)"
            assert p['odd_edges'] == 0
    c['depth'] = max(dist.values())
    return c, lv


def items_vs_pockets(info, lv):
    """compare the decoder's lining items (edge components of the open triangles after a level) with
    the canonical pockets.  Returns (levels where items == pockets, levels)."""
    real = info['real']; ok = 0
    for items, L in zip(info['items_per_level'], lv):
        a = sorted(sorted(tuple(sorted(real[v] for v in g)) for g in it[2]) for it in items)
        gr = defaultdict(list)
        for f, root in L['find'].items(): gr[root].append(f)
        b = sorted(sorted(x) for x in gr.values())
        ok += a == b
    assert len(info['items_per_level']) - 1 == len(lv) or len(info['items_per_level']) == len(lv)
    return ok, len(lv)


if __name__ == '__main__':
    import sys, random
    from gen3 import family
    for fam, n in (('delaunay', 1000), ('grid', 1000), ('stacked', 1000), ('flipmix', 500), ('susp', 200), ('cyclic', 30)):
        T = family(fam, n, 1); r = T[0][0]
        c, lv = summary(T, r); print(fam, len(T), dict(c))
