"""Counterexamples to "3D works exactly like 2D".

heegaard(a, b, m)  : S^3 = V u W, two solid tori.  V = coarse solid torus with core d_0..d_{b-1} (root r = d_0),
                     W = m nested a x b tori T_1 = dV, ..., T_m with prism layers (3 tets per prism) and a
                     core circle c_0..c_{a-1}.  A vertex of T_l is adjacent only to T_{l-1}, T_l, T_{l+1}.
knot_sphere(m)     : S^3 with a lattice trefoil K; N = union of the stars of the vertices of K (a knotted solid
                     torus), X = the rest (trefoil exterior); a collar of m prism layers is inserted along dN.
"""
import sys, itertools, time
from collections import defaultdict, Counter
import numpy as np
from gen3 import norm, check_manifold, bfs_dist, cone_ball
from analysis3 import pockets, surface_stats, UF


def prism(tri, lo, hi):
    """staircase triangulation of triangle x [lo, hi]; tri = vertex ids in a global order, lo/hi = id maps"""
    u, v, w = sorted(tri)
    return [(lo(u), lo(v), lo(w), hi(w)), (lo(u), lo(v), hi(v), hi(w)), (lo(u), hi(u), hi(v), hi(w))]


def heegaard(a, b, m):
    assert a >= 3 and b >= 3 and m >= 1
    def T(i, j, l): return ((l * a) + i % a) * b + j % b
    base = m * a * b
    def c(i): return base + i % a            # core of W
    def d(j): return base + a + j % b        # core of V
    tets = []
    tri = []
    for i in range(a):
        for j in range(b):
            P, Q, P2, Q2 = (i, j), (i, j + 1), (i + 1, j), (i + 1, j + 1)
            tri += [(P, Q, Q2), (P, P2, Q2)]             # diagonal (i,j)-(i+1,j+1) in every square
    for l in range(m - 1):                               # prism layers T_{l+1} -> T_{l+2}
        for f in tri:
            ids = [T(i, j, 0) for i, j in f]
            tets += prism(ids, lambda x: x + l * a * b, lambda x: x + (l + 1) * a * b)
    for i in range(a):                                   # W core: C_a x cone(C_b), glued to T_m
        for j in range(b):
            P, Q, P2, Q2 = T(i, j, m - 1), T(i, j + 1, m - 1), T(i + 1, j, m - 1), T(i + 1, j + 1, m - 1)
            tets += [(c(i), P, Q, Q2), (c(i), P, P2, Q2), (c(i), c(i + 1), P2, Q2)]
    for j in range(b):                                   # V: cone(C_a) x C_b, glued to T_1
        for i in range(a):
            P, Q, P2, Q2 = T(i, j, 0), T(i + 1, j, 0), T(i, j + 1, 0), T(i + 1, j + 1, 0)
            tets += [(d(j), P, Q, Q2), (d(j), P, P2, Q2), (d(j), d(j + 1), P2, Q2)]
    return norm(tets), d(0), dict(torus=lambda v: v // (a * b) + 1 if v < base else None)


# ---------------------------------------------------------------- trefoil
def trefoil_path():
    """closed lattice path of the closure of the 2-braid sigma_1^3, scaled (2, 2, 3)"""
    def seg(pts):
        out = [pts[0]]
        for q in pts[1:]:
            p = out[-1]
            while p != q:
                p = tuple(p[i] + (q[i] > p[i]) - (q[i] < p[i]) for i in range(3)); out.append(p)
        return out
    def under(x): return [(x, 0, 0), (x + 2, 0, 0), (x + 2, 2, 0), (x + 4, 2, 0)]
    def over(x): return [(x, 2, 0), (x, 2, 1), (x + 2, 2, 1), (x + 2, 0, 1), (x + 4, 0, 1), (x + 4, 0, 0)]
    inner = [(12, 2, 0), (12, 4, 0), (0, 4, 0), (0, 2, 0)]
    outer = [(12, 0, 0), (14, 0, 0), (14, 6, 0), (-2, 6, 0), (-2, 0, 0), (0, 0, 0)]
    # start at (0,0,0): under, over, under, outer closure -> (0,0,0)?  follow the strand through the braid
    pts = under(0) + over(4)[1:] + under(8)[1:] + inner[1:] + over(0)[1:] + under(4)[1:] + over(8)[1:] + outer[1:]
    pts = [(2 * x + 6, 2 * y + 2, 3 * z + 2) for x, y, z in pts]
    path = seg(pts); assert path[0] == path[-1]; path = path[:-1]
    assert len(set(path)) == len(path), "path is not simple"
    return path


def freudenthal(nx, ny, nz):
    def vid(x, y, z): return (x * (ny + 1) + y) * (nz + 1) + z
    tets = []
    for x in range(nx):
        for y in range(ny):
            for z in range(nz):
                for perm in itertools.permutations(range(3)):
                    cc = [x, y, z]; t = [vid(*cc)]
                    for ax in perm:
                        cc[ax] += 1; t.append(vid(*cc))
                    tets.append(tuple(t))
    return cone_ball(tets, (nx + 1) * (ny + 1) * (nz + 1)), vid


def insert_collar(tets, inside, m):
    """tets: closed 3-manifold; inside: set of tets (N) whose boundary T is a closed surface.
    Cut along T and insert T x [0, m] (m prism layers).  Copy 0 stays with the outside (X), copy m with N.
    Returns (tets, layer) with layer[v] = index of the torus copy of v (None for the other vertices)."""
    cnt = defaultdict(int)
    for t in inside:
        for f in itertools.combinations(t, 3): cnt[f] += 1
    T = sorted(f for f, c in cnt.items() if c == 1)
    tv = sorted({v for f in T for v in f}); nv = max(v for t in tets for v in t) + 1
    idx = {v: i for i, v in enumerate(tv)}
    def copy(v, l): return v if l == 0 else nv + (l - 1) * len(tv) + idx[v]
    out = [t for t in tets if t not in inside]
    out += [tuple(copy(v, m) if v in idx else v for v in t) for t in inside]
    for l in range(m):
        for f in T: out += prism(f, lambda x: copy(x, l), lambda x: copy(x, l + 1))
    layer = {}
    for v in tv:
        for l in range(m + 1): layer[copy(v, l)] = l
    return norm(out), layer, T


def knot_sphere(m):
    path = trefoil_path()
    X = [p[0] for p in path]; Y = [p[1] for p in path]; Z = [p[2] for p in path]
    nx, ny, nz = max(X) + 2, max(Y) + 2, max(Z) + 2
    assert min(X) >= 2 and min(Y) >= 2 and min(Z) >= 2
    S, vid = freudenthal(nx, ny, nz)
    K = [vid(*p) for p in path]
    es = {tuple(sorted(e)) for t in S for e in itertools.combinations(t, 2)}
    ch = True                                  # cut corners over diagonal edges until K is a full subcomplex
    while ch:
        ch = False
        for i in range(len(K)):
            if tuple(sorted((K[i - 1], K[(i + 1) % len(K)]))) in es: del K[i]; ch = True; break
    Ks = set(K)
    assert all(tuple(sorted((K[i], K[(i + 1) % len(K)]))) in es for i in range(len(K))), "knot is not an edge path"
    assert sum(1 for e in es if e[0] in Ks and e[1] in Ks) == len(K), "knot is not a full subcomplex"
    N = {t for t in S if Ks & set(t)}
    out, layer, T = insert_collar(S, N, m)
    return out, K, dict(layer=layer, N=N, S=S, T=T)


# ---------------------------------------------------------------- pi_1 test
S3 = list(itertools.permutations(range(3)))
MUL = [[S3.index(tuple(p[q[i]] for i in range(3))) for q in S3] for p in S3]
INV = [S3.index(tuple(sorted(range(3), key=lambda i: p[i]))) for p in S3]


def count_homs_S3(tets):
    """number of homomorphisms pi_1(|tets|) -> S_3  (6 for Z, the group of a solid torus; 12 for the trefoil group).
    Edge labelling with a spanning tree set to the identity, triangle relations, propagation + backtracking."""
    sys.setrecursionlimit(100000)
    tris = sorted({f for t in tets for f in itertools.combinations(sorted(t), 3)})
    edges = sorted({e for f in tris for e in itertools.combinations(f, 2)})
    eid = {e: i for i, e in enumerate(edges)}
    val = [-1] * len(edges)
    uf = UF()
    for e in edges:
        if uf.find(e[0]) != uf.find(e[1]): uf.union(e[0], e[1]); val[eid[e]] = 0
    assert len({uf.find(v) for e in edges for v in e}) == 1, "not connected"
    T3 = [(eid[(f[0], f[1])], eid[(f[1], f[2])], eid[(f[0], f[2])]) for f in tris]   # g01 * g12 = g02
    inc = defaultdict(list)
    for i, t in enumerate(T3):
        for e in t: inc[e].append(i)

    def propagate(start, trail):
        st = list(start)
        while st:
            e = st.pop()
            for ti in inc[e]:
                x, y, z = T3[ti]; a, b, c = val[x], val[y], val[z]
                k = (a < 0) + (b < 0) + (c < 0)
                if k == 0:
                    if MUL[a][b] != c: return False
                elif k == 1:
                    if c < 0: val[z] = MUL[a][b]; trail.append(z); st.append(z)
                    elif b < 0: val[y] = MUL[INV[a]][c]; trail.append(y); st.append(y)
                    else: val[x] = MUL[c][INV[b]]; trail.append(x); st.append(x)
        return True

    trail0 = []
    assert propagate([i for i in range(len(edges)) if val[i] == 0], trail0)
    branches = [0]

    def rec(pos):
        while pos < len(edges) and val[pos] >= 0: pos += 1
        if pos == len(edges): return 1
        total = 0; branches[0] += 1
        for g in range(6):
            trail = [pos]; val[pos] = g
            if propagate([pos], trail): total += rec(pos + 1)
            for e in trail: val[e] = -1
        return total
    return rec(0)


def betti1(tets):
    """first Betti number over GF(2) of the complex spanned by tets (bitset elimination)"""
    tris = sorted({f for t in tets for f in itertools.combinations(sorted(t), 3)})
    edges = sorted({e for f in tris for e in itertools.combinations(f, 2)})
    verts = {v for e in edges for v in e}; eid = {e: i for i, e in enumerate(edges)}
    piv = {}; rank2 = 0
    for f in tris:
        x = 0
        for e in itertools.combinations(f, 2): x ^= 1 << eid[e]
        while x:
            h = x.bit_length() - 1
            if h in piv: x ^= piv[h]
            else: piv[h] = x; rank2 += 1; break
    uf = UF(); comp = len(verts)
    for e in edges:
        if uf.find(e[0]) != uf.find(e[1]): uf.union(*e); comp -= 1
    return len(edges) - (len(verts) - comp) - rank2


def report_levels(tets, r, label, layer=None, show=None):
    dist, lv = pockets(tets, r)
    print('%s: %d vertices, %d tetrahedra, depth %d' % (label, len(dist), len(tets), max(dist.values())))
    c = Counter()
    for L in lv:
        for p in L['pockets']:
            kind = 'pinched' if p['genus'] is None else 'genus %d' % p['genus']
            c[kind] += 1
            if show is None or L['level'] in show:
                print('   level %3d: lining V=%d E=%d F=%d  chi=%d  components=%d  closed 2-manifold=%s  -> %s; shell %d tets'
                      % (L['level'], p['V'], p['E'], p['F'], p['chi'], p['edge_comp'], p['manifold'], kind, p['shell']))
    print('   pockets by lining type:', dict(c))
    return dist, lv


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'torus'
    from tct3d import run
    from test3 import roundtrip
    if what == 'torus':
        a, b, m = (int(x) for x in sys.argv[2:5]) if len(sys.argv) > 4 else (4, 4, 8)
        T, r, aux = heegaard(a, b, m)
        check_manifold(T)
        print('heegaard(%d,%d,%d): closed 3-manifold check passed; b1(GF2) = %d; |Hom(pi_1, S_3)| = %d (1-connected: 1)'
              % (a, b, m, betti1(T), count_homs_S3(T)))
        dist, lv = report_levels(T, r, 'two solid tori')
        tor = aux['torus']; by = defaultdict(set)
        for v, dv in dist.items():
            if tor(v): by[tor(v)].add(dv)
        print('   BFS depths on the nested tori T_l:', {l: sorted(s) for l, s in sorted(by.items())})
        # the far region itself: solid torus?
        for L in lv:
            k = L['level']
            far = [t for t in T if min(dist[v] for v in t) >= k]
            if far:
                print('   far region at depth >= %d: %d tets, b1 = %d, |Hom(pi_1, S_3)| = %d'
                      % (k, len(far), betti1(far), count_homs_S3(far)))
        root = next(t for t in T if r in t); root = (r,) + tuple(v for v in root if v != r)
        e, cdr = roundtrip(T, root, 'tct')
        print('   TCT3D round trip ok: %d tets, %d blocks, prefix %.3f, KT %.3f bits/tet'
              % (len(T), len(e['blocks']), cdr.pbits / len(T), cdr.kt_total() / len(T)))
    else:
        m = int(sys.argv[2]) if len(sys.argv) > 2 else 100
        t0 = time.time()
        T, K, aux = knot_sphere(m)
        print('knot sphere: knot with %d edges, grid sphere %d tets, N = %d tets, collar %d layers x %d triangles; %d tets in all (%.0f s)'
              % (len(K), len(aux['S']), len(aux['N']), m, len(aux['T']), len(T), time.time() - t0), flush=True)
        print('   dN:', {k: v for k, v in surface_stats(aux['T']).items() if k in ('V', 'E', 'F', 'chi', 'edge_comp', 'manifold', 'genus')})
        N = sorted(aux['N']); X = [t for t in aux['S'] if t not in aux['N']]
        print('   N (stars of the knot vertices): b1 = %d, |Hom(pi_1, S_3)| = %d   (solid torus: 1, 6)' % (betti1(N), count_homs_S3(N)), flush=True)
        print('   X (the rest of the sphere)    : b1 = %d, |Hom(pi_1, S_3)| = %d   (trefoil exterior: 1, 12; unknot exterior: 1, 6)'
              % (betti1(X), count_homs_S3(X)), flush=True)
        if 'nocheck' not in sys.argv: check_manifold(T); print('   closed 3-manifold check passed (%.0f s)' % (time.time() - t0), flush=True)
        r = K[0]
        dist, lv = report_levels(T, r, 'trefoil sphere, root on the knot', show=())
        c = max(dist[v] for v in K); layer = aux['layer']
        print('   max depth of a knot vertex: %d' % c)
        good = []
        for L in lv:
            ps = L['pockets']
            if len(ps) == 1 and ps[0]['genus'] == 1 and all(v in layer and 0 < layer[v] < m for f in L['find'] for v in f):
                good.append(L['level'])
        print('   levels whose far region is ONE pocket with a genus-1 lining lying strictly inside the collar: %s'
              % ('%d levels between %d and %d' % (len(good), good[0], good[-1]) if good else 'none'))
        if good:
            k = good[len(good) // 2]
            p = lv[k - 1]['pockets'][0]
            print('   example level %d: lining V=%d E=%d F=%d chi=%d components=%d closed 2-manifold=%s genus=%s'
                  % (k, p['V'], p['E'], p['F'], p['chi'], p['edge_comp'], p['manifold'], p['genus']))
            far = [t for t in T if min(dist[v] for v in t) >= k]
            print('   far region at depth >= %d: %d tets' % (k, len(far)), flush=True)
            if 'pi1' in sys.argv:
                print('   far region: b1 skipped, |Hom(pi_1, S_3)| = %d  (12 = not a solid torus)' % count_homs_S3(far), flush=True)
        if 'code' in sys.argv:
            root = next(t for t in T if r in t); root = (r,) + tuple(v for v in root if v != r)
            e, cdr = roundtrip(T, root, 'tct')
            print('   TCT3D round trip ok: %d tets, %d blocks, prefix %.3f, KT %.3f bits/tet (%.0f s)'
                  % (len(T), len(e['blocks']), cdr.pbits / len(T), cdr.kt_total() / len(T), time.time() - t0))
