# tutte_area.py  version 2  (2026-12-12)
"""Equal-area drawing of a big triangulated disk by re-weighted Tutte embeddings.

The outline is a fixed convex polygon; every inner vertex is the weighted average of its neighbours
(one sparse linear solve; any positive weights give a planar straight-line drawing). After each solve
the weight of every edge is multiplied by (area of its faces / ideal area)^gamma: faces that are too big
pull their corners together, faces that are too small let go. Each step moves the whole drawing at
once, so it copes with very different scales where vertex-by-vertex optimisers stall."""
import math
import numpy as np
import scipy.sparse as sp, scipy.sparse.linalg as spla


def _tri(X, Y, F):
    a, b, c = F[:, 0], F[:, 1], F[:, 2]
    return 0.5 * ((X[b] - X[a]) * (Y[c] - Y[a]) - (X[c] - X[a]) * (Y[b] - Y[a]))


def tutte_edges(F):
    return np.array(sorted({(min(p, q), max(p, q)) for a, b, c in F for p, q in ((a, b), (b, c), (c, a))}))


def tutte_area(F, bnd, iters=300, gamma=0.5, report=None, outline=None, w0=None, adaptive=False):
    n = int(F.max()) + 1
    isb = np.zeros(n, bool); isb[bnd] = True
    inner = np.where(~isb)[0]; m = len(inner); pin = -np.ones(n, int); pin[inner] = np.arange(m)
    E = tutte_edges(F)
    eid = {tuple(e): i for i, e in enumerate(E)}
    fe = np.array([[eid[(min(p, q), max(p, q))] for p, q in ((a, b), (b, c), (c, a))] for a, b, c in F])
    k = len(bnd)
    if outline is None:                          # regular polygon, first outline vertex at the bottom
        ang = -math.pi / 2 - 2 * math.pi * np.arange(k) / k
        outline = np.c_[np.cos(ang), np.sin(ang)]
    BX = np.zeros(n); BY = np.zeros(n); BX[bnd] = outline[:, 0]; BY[bnd] = outline[:, 1]
    a_, b_ = E[:, 0], E[:, 1]
    def solve(w):
        rows, cols, vals = [], [], []; rx = np.zeros(m); ry = np.zeros(m); diag = np.zeros(m)
        for p, q in ((a_, b_), (b_, a_)):
            ok = ~isb[p]
            np.add.at(diag, pin[p[ok]], w[ok])
            bb = ok & isb[q]
            np.add.at(rx, pin[p[bb]], w[bb] * BX[q[bb]]); np.add.at(ry, pin[p[bb]], w[bb] * BY[q[bb]])
            ii = ok & ~isb[q]; rows.append(pin[p[ii]]); cols.append(pin[q[ii]]); vals.append(-w[ii])
        A = sp.csc_matrix((np.concatenate(vals + [diag]), (np.concatenate(rows + [np.arange(m)]),
                           np.concatenate(cols + [np.arange(m)]))), shape=(m, m))
        lu = spla.splu(A)
        X = BX.copy(); Y = BY.copy(); X[inner] = lu.solve(rx); Y[inner] = lu.solve(ry)
        return X, Y
    w = np.ones(len(E)) if w0 is None else np.asarray(w0, float).copy(); best = None; g = gamma
    flip = 1.0
    X, Y = solve(w)
    if _tri(X, Y, F).sum() < 0: BX[:] = -BX; flip = -1.0; X, Y = solve(w)
    for it in range(iters):
        A = _tri(X, Y, F)
        if A.min() <= 0: break                   # (cannot happen with positive weights; numerical guard)
        lr = np.log(A / A.mean())
        score = np.mean(np.abs(lr))
        if best is None or score < best[0]:
            best = (score, X.copy(), Y.copy(), w.copy(), lr)
            if adaptive: g = min(gamma, g * 1.25)
        elif adaptive:                           # worse: back to the best weights, smaller step
            g *= 0.5; w = best[3].copy(); lr = best[4]
            if g < 1e-3: break
        if report: report(it, X, Y, A, g)
        step = np.zeros(len(E)); cnt = np.zeros(len(E))
        np.add.at(step, fe.ravel(), np.repeat(lr, 3)); np.add.at(cnt, fe.ravel(), 1)
        w *= np.exp(np.clip(g * step / cnt, -2, 2))
        w /= np.exp(np.mean(np.log(w))); w = np.clip(w, 1e-30, 1e30)
        X, Y = solve(w)
    return best[1], best[2]
