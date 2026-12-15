# relax_big.py  version 6  (2026-12-12)
"""Short-range force relaxation for big triangulated disks (thousands of vertices).

Same model as the live plotter, but every force is local, so the cost grows linearly with size:
  - edges are rubber bands that pull (energy L^2);
  - every vertex is pushed away from its `knn` nearest vertices (c / d^power; the pairs are found
    with a k-d tree and refreshed every `refresh` steps), so the cost stays linear even when the
    start has very different scales (as a circle packing does);
  - every vertex is pushed away from the opposite edge of each of its own faces (this keeps faces
    from turning into slivers).
vscale (optional, one number per vertex) scales the ideal size around each vertex: push between u and w uses
the mean of their scales, the push of a face's edge on its vertex uses that vertex's scale; area goes with
scale squared. deflate (optional, one weight per face) adds weight * area of the face to the energy: big faces
that have no vertices inside to push them open shrink, and their neighbours take the room. Only p0 of the first TC is fixed (optionally also every vertex not in `movable`, for relaxing in blocks). A step that would flip a face or make the outline cross itself is
refused, so the drawing stays planar. Start from a planar layout (e.g. the circle packing).
"""
import math
import numpy as np
from scipy.spatial import cKDTree


def _tri(X, Y, F):
    a, b, c = F[:, 0], F[:, 1], F[:, 2]
    return 0.5 * ((X[b] - X[a]) * (Y[c] - Y[a]) - (X[c] - X[a]) * (Y[b] - Y[a]))


def _outline_crosses(P):
    """does the closed polygon P cross itself? (sweep over x-sorted segment pairs that can meet)"""
    k = len(P); A = P; B = np.roll(P, -1, axis=0)
    lo = np.minimum(A, B); hi = np.maximum(A, B)
    order = np.argsort(lo[:, 0]); active = []
    def orient(p, q, r): return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    for i in order:
        active = [j for j in active if hi[j, 0] >= lo[i, 0]]
        for j in active:
            if abs(i - j) in (1, k - 1): continue
            if hi[j, 1] < lo[i, 1] or hi[i, 1] < lo[j, 1]: continue
            if (orient(A[i], B[i], A[j]) * orient(A[i], B[i], B[j]) < 0 and
                    orient(A[j], B[j], A[i]) * orient(A[j], B[j], B[i]) < 0): return True
        active.append(i)
    return False


def relax(X0, Y0, F, bnd, anchor, power=3.0, edge_push=1.0, knn=12, iters=3000, refresh=25,
          report=None, movable=None, l0=None, vscale=None, deflate=None):
    n = len(X0); knn = min(knn, n - 1)            # small graphs: fewer neighbours than knn
    E = np.array(sorted({(min(p, q), max(p, q)) for a, b, c in F for p, q in ((a, b), (b, c), (c, a))}))
    # vertex / opposite edge of each face
    VEv = np.r_[F[:, 0], F[:, 1], F[:, 2]]
    VEa = np.r_[F[:, 1], F[:, 2], F[:, 0]]
    VEb = np.r_[F[:, 2], F[:, 0], F[:, 1]]
    free = np.array([i for i in range(n) if i != anchor and (movable is None or movable[i])]); m = len(free)
    X = X0.copy(); Y = Y0.copy()
    A0 = _tri(X, Y, F)
    if l0 is None:                                # typical face (the median, not swayed by a few huge ones);
        l0 = math.sqrt(4 * np.median(A0) / math.sqrt(3))   # pass l0 for a fixed frame: frame area / faces
    p = power
    c = 2 * l0 ** (p + 2) / p                     # push = pull at distance l0
    vsc = np.ones(n) if vscale is None else np.asarray(vscale, float)
    pot = lambda d, k=1.0: k * c * d ** -p
    fac = lambda d, k=1.0: -k * c * p * d ** (-p - 2)
    kE = vsc[np.r_[F[:, 0], F[:, 1], F[:, 2]]] ** (p + 2)            # per (vertex, opposite edge) pair
    state = {'pairs': None, 'age': 10 ** 9}

    def pairs(Xc, Yc):
        if state['age'] >= refresh:
            tree = cKDTree(np.c_[Xc, Yc])
            _, nb = tree.query(np.c_[Xc, Yc], k=knn + 1)
            P = np.c_[np.repeat(np.arange(n), knn), nb[:, 1:].ravel()]
            P = np.unique(np.sort(P, axis=1), axis=0)
            state['pairs'] = P[P[:, 0] != P[:, 1]]
            state['age'] = 0
        return state['pairs']

    def unpack(z):
        Xc = X.copy(); Yc = Y.copy(); Xc[free] = z[:m]; Yc[free] = z[m:]; return Xc, Yc

    def energy(z, grad=True, check=True):
        Xc, Yc = unpack(z)
        A = _tri(Xc, Yc, F)
        if A.min() <= 0: return np.inf, None
        if check and _outline_crosses(np.c_[Xc[bnd], Yc[bnd]]): return np.inf, None
        DX = Xc[E[:, 0]] - Xc[E[:, 1]]; DY = Yc[E[:, 0]] - Yc[E[:, 1]]
        En = np.sum(DX ** 2 + DY ** 2)
        P = pairs(Xc, Yc)
        PX = Xc[P[:, 0]] - Xc[P[:, 1]]; PY = Yc[P[:, 0]] - Yc[P[:, 1]]
        d = np.sqrt(PX ** 2 + PY ** 2)
        kP = ((vsc[P[:, 0]] + vsc[P[:, 1]]) / 2) ** (p + 2)
        En += np.sum(pot(d, kP))
        ex, ey = Xc[VEb] - Xc[VEa], Yc[VEb] - Yc[VEa]
        tt = np.clip(((Xc[VEv] - Xc[VEa]) * ex + (Yc[VEv] - Yc[VEa]) * ey) / (ex ** 2 + ey ** 2), 0, 1)
        wx, wy = Xc[VEv] - (Xc[VEa] + tt * ex), Yc[VEv] - (Yc[VEa] + tt * ey)
        de = np.sqrt(wx ** 2 + wy ** 2)
        En += edge_push * np.sum(kE * c * de ** -p)
        if deflate is not None: En += np.sum(deflate * A)
        if not np.isfinite(En): return np.inf, None
        if not grad: return En, None
        gX = np.zeros(n); gY = np.zeros(n)
        gX += np.bincount(E[:, 0], 2 * DX, n); gX += np.bincount(E[:, 1], -2 * DX, n)
        gY += np.bincount(E[:, 0], 2 * DY, n); gY += np.bincount(E[:, 1], -2 * DY, n)
        q = fac(d, kP)
        gX += np.bincount(P[:, 0], q * PX, n); gX += np.bincount(P[:, 1], -q * PX, n)
        gY += np.bincount(P[:, 0], q * PY, n); gY += np.bincount(P[:, 1], -q * PY, n)
        k_ = edge_push * fac(de, kE)
        gX += np.bincount(VEv, k_ * wx, n); gY += np.bincount(VEv, k_ * wy, n)
        gX += np.bincount(VEa, -k_ * wx * (1 - tt), n); gY += np.bincount(VEa, -k_ * wy * (1 - tt), n)
        gX += np.bincount(VEb, -k_ * wx * tt, n); gY += np.bincount(VEb, -k_ * wy * tt, n)
        if deflate is not None:
            for a, b, cc in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                gX += np.bincount(F[:, a], 0.5 * deflate * (Yc[F[:, b]] - Yc[F[:, cc]]), n)
                gY += np.bincount(F[:, a], 0.5 * deflate * (Xc[F[:, cc]] - Xc[F[:, b]]), n)
        return En, np.r_[gX[free], gY[free]]

    z = np.r_[X[free], Y[free]]
    E_, g = energy(z)
    mem = []
    for it in range(iters):
        state['age'] += 1
        if state['age'] >= refresh:              # new neighbour pairs: energy landscape shifts slightly
            E_, g = energy(z); mem = []
        q = g.copy(); al = []
        for si, yi in reversed(mem):
            rho = 1 / (yi @ si); a = rho * (si @ q); al.append((rho, a, si, yi)); q -= a * yi
        if mem: q *= (mem[-1][0] @ mem[-1][1]) / (mem[-1][1] @ mem[-1][1])
        else: q *= 1e-3 * l0 / max(np.linalg.norm(g), 1e-300)
        for rho, a, si, yi in reversed(al):
            b = rho * (yi @ q); q += (a - b) * si
        dvec = -q
        if dvec @ g >= 0: dvec = -g * 1e-3 * l0 / np.linalg.norm(g); mem = []
        t = 1.0
        while t > 1e-12:
            zn = z + t * dvec
            En, _ = energy(zn, grad=False)
            if En <= E_ + 1e-4 * t * (dvec @ g): break
            t *= 0.5
        if t <= 1e-12: mem = []; continue
        En, gn = energy(zn)
        sv, yv = zn - z, gn - g
        if sv @ yv > 1e-300:
            mem.append((sv, yv))
            if len(mem) > 10: mem.pop(0)
        z, E_, g = zn, En, gn
        if report and it % 250 == 0: report(it, *unpack(z))
    return unpack(z)
