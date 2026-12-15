# balls.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Vertex-free fillings of triangulated surfaces by tetrahedra (3D analogue of MOP completion).
Faces/tets are frozensets of vertex labels."""
import os
import sys, itertools
from collections import Counter, defaultdict
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from enum_tri import all_triangulations
fs = frozenset

def spheres(n): return [[fs(f) for f in T] for T in all_triangulations(n)]
def edges_of(faces): return {fs(e) for f in faces for e in itertools.combinations(sorted(f), 2)}
def degrees(faces):
    d = Counter()
    for e in edges_of(faces):
        for v in e: d[v] += 1
    return d

def is_stacked(faces):
    """stacked (Apollonian) sphere: reducible to K4 by deleting degree-3 vertices"""
    F = set(faces)
    while len(F) > 4:
        d = degrees(F); v = next((v for v in d if d[v] == 3), None)
        if v is None: return False
        st = [f for f in F if v in f]; nb = fs(set().union(*st) - {v})
        F -= set(st); F.add(nb)
    return True

def cone(faces, v):
    """fan filling: v * (S minus open star of v)"""
    return [f | {v} for f in faces if v not in f]

def tet_faces(t): return [fs(c) for c in itertools.combinations(sorted(t), 3)]

def fillings(bfaces, nint=0, require=(), max_tets=None, limit=None):
    """all sets of tets on V(S) + nint extra vertices such that every boundary face is in exactly one
    tet, every other triangle in 0 or 2, and all vertex links are discs/spheres (3-manifold, boundary S).
    require: edges that must be present."""
    B = set(bfaces); V = sorted(set().union(*B)); bv = set(V)
    V = V + [max(V) + 1 + i for i in range(nint)]
    require = [fs(e) for e in require]
    cnt = Counter(); tets = []; out = []
    order = sorted(B, key=sorted)
    def deficient():
        for f in order:
            if cnt[f] == 0: return f
        for f, c in cnt.items():
            if c == 1 and f not in B: return f
        return None
    def rec():
        if limit and len(out) >= limit: return
        f = deficient()
        if f is None:
            T = list(tets)
            if nint and not set(V) <= set().union(*T): return
            E = edges_of(T)
            if all(e in E for e in require) and is_manifold(T, B): out.append(T)
            return
        if max_tets and len(tets) >= max_tets: return
        for v in V:
            if v in f: continue
            t = f | {v}
            if t in tetset: continue
            tf = tet_faces(t)
            if any(cnt[g] >= (1 if g in B else 2) for g in tf): continue
            for g in tf: cnt[g] += 1
            tets.append(t); tetset.add(t)
            rec()
            tets.pop(); tetset.discard(t)
            for g in tf:
                cnt[g] -= 1
                if cnt[g] == 0: del cnt[g]
    tetset = set(); rec(); return out

def surface_ok(tris, boundary_cycle_edges):
    """tris: 2-complex; must be a disc with given boundary edges (or a sphere if none)"""
    ec = Counter(fs(e) for t in tris for e in itertools.combinations(sorted(t), 2))
    if any(c > 2 for c in ec.values()): return False
    if {e for e, c in ec.items() if c == 1} != set(boundary_cycle_edges): return False
    vs = set().union(*tris)
    # connected + vertex links connected
    adj = defaultdict(set)
    for t in tris:
        for e in itertools.combinations(sorted(t), 2): adj[fs(e)].add(t)
    seen = {tris[0]}; st = [tris[0]]
    while st:
        t = st.pop()
        for e in itertools.combinations(sorted(t), 2):
            for u in adj[fs(e)]:
                if u not in seen: seen.add(u); st.append(u)
    if len(seen) != len(tris): return False
    for v in vs:
        star = [t for t in tris if v in t]
        s2 = {star[0]}; st = [star[0]]
        while st:
            t = st.pop()
            for u in star:
                if u not in s2 and len(u & t) == 2: s2.add(u); st.append(u)
        if len(s2) != len(star): return False
    chi = len(vs) - len(ec) + len(tris)
    return chi == (1 if boundary_cycle_edges else 2)

def is_manifold(T, B):
    V = set().union(*T)
    for v in V:
        link = [fs(t - {v}) for t in T if v in t]
        bl = [fs(f - {v}) for f in B if v in f]
        if not link or not surface_ok(link, bl): return False
    return True

def interior_edges(T, B): return edges_of(T) - edges_of(B)
def interior_faces(T, B): return {f for t in T for f in tet_faces(t)} - set(B)

def shelling(T, B):
    """a shelling order (peeling from the boundary, front always a 2-sphere) or None"""
    T = [fs(t) for t in T]
    dead = set()
    def rec(rem, front):
        if len(rem) == 1: return [next(iter(rem))]
        if rem in dead: return None
        fv = set().union(*front); fe = edges_of(front)
        for t in rem:
            on = [f for f in tet_faces(t) if f in front]
            k = len(on)
            if k == 0: continue
            if k == 1 and (t - on[0]) <= fv: continue
            if k == 2 and (t - (on[0] & on[1])) in fe: continue
            r = rec(rem - {t}, front ^ set(tet_faces(t)))
            if r is not None: return [t] + r
        dead.add(rem); return None
    return rec(fs(T), fs(B))

def min_flips(faces, kmax):
    """least number of edge flips needed to reduce S to K4 by flips + degree-3 deletions, every flip
    creating a brand-new edge (= least number of interior edges of a shellable vertex-free ball).
    Returns k <= kmax or None."""
    F0 = fs(faces); E0 = fs(edges_of(faces))
    for k in range(kmax + 1):
        dead = set()
        def rec(F, seen, k):
            if len(F) == 4: return True
            key = (F, seen, k)
            if key in dead: return False
            adj = defaultdict(list)
            for f in F:
                for e in itertools.combinations(sorted(f), 2): adj[fs(e)].append(f)
            deg = Counter(v for e in adj for v in e)
            for v, d in deg.items():
                if d == 3:
                    st = [f for f in F if v in f]; nb = fs(set().union(*st) - {v})
                    if nb in F: continue
                    if rec((F - set(st)) | {nb}, seen, k): return True
            if k:
                for e, (f1, f2) in adj.items():
                    c = (f1 | f2) - e
                    if c in seen: continue
                    a, b = e; x, y = c
                    G = (F - {f1, f2}) | {fs((a, x, y)), fs((b, x, y))}
                    if rec(G, seen | {c}, k - 1): return True
            dead.add(key); return False
        if rec(F0, E0, k): return k
    return None
