# tct_area.py  version 1  (2026-11-26)
"""Equal-area straight-line drawing of a triangulation, root TC left out.

    from tct_area import *
    faces = uniform_graph(500, seed=1); r, v0, _ = faces[0]
    info = analyse(faces, r, v0)
    L = area_layout(faces, info, r, v0)
    plot_with_tree(faces, L, info, out='g.png')

How it works
 1. The whole graph is drawn in the triangle as before: r bottom-left, v0 bottom-right, the
    face behind the edge r-v0 hidden (its third vertex on top).
 2. Start: the de Fraysseix-Pach-Pollack grid drawing (fpp.py). It is planar and puts every
    vertex on a (2n-4) x (n-2) grid, so no face is crushed, however deep the TC tree is.
 3. Move the vertices (all but the three corners) to lower an energy, never accepting a step
    that flips or flattens a face. Every face stays counter-clockwise inside a fixed triangle,
    so the drawing stays planar at every step.
      faces outside the root TC: area term A/a + a/A (2 at the ideal area a) plus a small shape
                                 term that keeps them from becoming needles;
      faces of the root TC:      the same area term with a tiny target, so they shrink to slivers
                                 along the two sides through r. They are not drawn.
    a = (triangle area) / (number of faces left), up to the slivers.
"""
import math
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
from tct_viz import analyse, uniform_graph, Layout
from fpp import fpp


def _tri(X, Y, F):
    a, b, c = F[:, 0], F[:, 1], F[:, 2]
    return 0.5 * ((X[b] - X[a]) * (Y[c] - Y[a]) - (X[c] - X[a]) * (Y[b] - Y[a]))


def _template(faces, r, v0, shape=0.05, sliver=0.02, iters=3000, verbose=False):
    """stage 1: whole graph in the triangle from the FPP grid drawing, root faces shrunk to slivers"""
    pos, seq = fpp(faces, r, v0)
    top = seq[-1]
    V = sorted(pos); idx = {v: i for i, v in enumerate(V)}; n = len(V)
    gx = 2 * n - 4; gy = n - 2
    X0 = np.array([pos[v][0] / gx for v in V], float)
    Y0 = np.array([pos[v][1] / gy * math.sqrt(3) / 2 for v in V], float)
    outer = {r, v0, top}
    drawn = [f for f in faces if set(f) != outer]
    F = np.array([[idx[v] for v in f] for f in drawn])
    star = np.array([r in f for f in drawn])
    assert _tri(X0, Y0, F).min() > 0, 'start drawing not planar'
    fixed = np.zeros(n, bool)
    for v in outer: fixed[idx[v]] = True
    free = np.where(~fixed)[0]; m = len(free)
    total = math.sqrt(3) / 4
    a_ideal = total / ((~star).sum() + sliver * star.sum())
    tgt = np.where(star, sliver * a_ideal, a_ideal)
    shp = np.where(star, 0.0, shape)
    c4 = 4 * math.sqrt(3)
    a_, b_, c_ = F[:, 0], F[:, 1], F[:, 2]

    def unpack(z):
        X = X0.copy(); Y = Y0.copy(); X[free] = z[:m]; Y[free] = z[m:]
        return X, Y

    def energy(z, grad=True):
        X, Y = unpack(z)
        A = _tri(X, Y, F)
        if A.min() <= 0: return np.inf, None
        Q = ((X[a_] - X[b_]) ** 2 + (Y[a_] - Y[b_]) ** 2 + (X[b_] - X[c_]) ** 2 + (Y[b_] - Y[c_]) ** 2
             + (X[c_] - X[a_]) ** 2 + (Y[c_] - Y[a_]) ** 2)
        E = np.sum(A / tgt + tgt / A) + np.sum(shp * Q / (c4 * A))
        if not grad: return E, None
        dA = 1 / tgt - tgt / A ** 2 - shp * Q / (c4 * A ** 2)
        dQ = shp / (c4 * A)
        gX = np.zeros(n); gY = np.zeros(n)
        for p, q, o in ((a_, b_, c_), (b_, c_, a_), (c_, a_, b_)):
            np.add.at(gX, p, dA * 0.5 * (Y[q] - Y[o]) + dQ * 2 * (2 * X[p] - X[q] - X[o]))
            np.add.at(gY, p, dA * 0.5 * (X[o] - X[q]) + dQ * 2 * (2 * Y[p] - Y[q] - Y[o]))
        return E, np.r_[gX[free], gY[free]]

    z = np.r_[X0[free], Y0[free]]
    E, g = energy(z)
    S, Yv = [], []
    it = -1
    for it in range(iters):                          # L-BFGS with a flip-proof backtracking search
        q = g.copy(); al = []
        for si, yi in reversed(list(zip(S, Yv))):
            rho = 1 / (yi @ si); a = rho * (si @ q); al.append((rho, a, si, yi)); q -= a * yi
        if S: q *= (S[-1] @ Yv[-1]) / (Yv[-1] @ Yv[-1])
        else: q *= 1e-3 / max(np.linalg.norm(g), 1e-300)
        for rho, a, si, yi in reversed(al):
            b = rho * (yi @ q); q += (a - b) * si
        d = -q
        if d @ g >= 0: d = -g * 1e-3 / np.linalg.norm(g); S, Yv = [], []
        t = 1.0
        while True:
            zn = z + t * d
            En, _ = energy(zn, grad=False)
            if En <= E + 1e-4 * t * (d @ g): break
            t *= 0.5
            if t < 1e-20: break
        if t < 1e-20:
            if not S: break
            S, Yv = [], []; continue
        En, gn = energy(zn)
        sv, yv = zn - z, gn - g
        if sv @ yv > 1e-300:
            S.append(sv); Yv.append(yv)
            if len(S) > 10: S.pop(0); Yv.pop(0)
        done = it > 50 and abs(E - En) < 1e-10 * abs(E)
        z, E, g = zn, En, gn
        if verbose and it % 500 == 0:
            X, Y = unpack(z); A = _tri(X, Y, F)[~star]
            print(f'it {it}: mean |log(A/a)| = {np.mean(np.abs(np.log(A / a_ideal))):.3f}')
        if done: break
    X, Y = unpack(z)
    A = _tri(X, Y, F)[~star]
    L = Layout({v: (X[idx[v]], Y[idx[v]]) for v in V})
    L.outer = (v0, r, top)
    L.skip = {frozenset(f) for f in faces if r in f}
    L.spread = float(np.mean(np.abs(np.log(A / a_ideal))))
    L.iterations = it + 1
    return L


def curve(s, bulge=0.04):
    """points on a slightly bulged equilateral triangle (strictly convex); s in [0, 3)"""
    C = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, math.sqrt(3) / 2]])
    s = np.mod(s, 3.0); i = np.minimum(s.astype(int), 2); t = s - i
    A = C[i]; B = C[(i + 1) % 3]
    P = A * (1 - t)[:, None] + B * t[:, None]
    D = B - A; N = np.c_[D[:, 1], -D[:, 0]]; N /= np.linalg.norm(N, axis=1)[:, None]
    return P + N * (bulge * 4 * t * (1 - t))[:, None]


def _lbfgs(energy, z, iters, verbose=None):
    E, g = energy(z)
    S, Yv = [], []
    it = 0; small = 0
    for it in range(iters):
        q = g.copy(); al = []
        for si, yi in reversed(list(zip(S, Yv))):
            rho = 1 / (yi @ si); a = rho * (si @ q); al.append((rho, a, si, yi)); q -= a * yi
        if S: q *= (S[-1] @ Yv[-1]) / (Yv[-1] @ Yv[-1])
        else: q *= 1e-3 / max(np.linalg.norm(g), 1e-300)
        for rho, a, si, yi in reversed(al):
            b = rho * (yi @ q); q += (a - b) * si
        d = -q
        if d @ g >= 0: d = -g * 1e-3 / np.linalg.norm(g); S, Yv = [], []
        t = 1.0
        while True:
            zn = z + t * d
            En, _ = energy(zn, grad=False)
            if En <= E + 1e-4 * t * (d @ g): break
            t *= 0.5
            if t < 1e-20: break
        if t < 1e-20:
            if not S: break
            S, Yv = [], []; continue
        En, gn = energy(zn)
        sv, yv = zn - z, gn - g
        if sv @ yv > 1e-300:
            S.append(sv); Yv.append(yv)
            if len(S) > 10: S.pop(0); Yv.pop(0)
        small = small + 1 if abs(E - En) < 1e-10 * abs(E) else 0
        done = it > 50 and small >= 30
        z, E, g = zn, En, gn
        if verbose and it % 1000 == 0: verbose(z, it)
        if done: break
    return z, it + 1


def area_layout(faces, info, r, v0, shape=0.05, elastic=0.0, rest=None, bulge=0.04, iters=30000, verbose=False,
                tpl_iters=0, warm=(1.0, 0.3), start=None, disk=False, pin_outline=False):
    """Equal-area drawing without the root TC: boundary (link of r) on a bulged triangle."""
    import scipy.sparse as sp, scipy.sparse.linalg as spla
    from collections import defaultdict
    tpl = None if disk else _template(faces, r, v0, shape=shape, iters=tpl_iters)
    T = {}
    for a, b, c in faces:
        T[(a, b)] = c; T[(b, c)] = a; T[(c, a)] = b
    seq = [v0]                                       # link of r
    while T[(r, seq[-1])] != v0: seq.append(T[(r, seq[-1])])
    kept = [f for f in faces if r not in f]
    V = sorted({v for f in kept for v in f}); idx = {v: i for i, v in enumerate(V)}
    n, k = len(V), len(seq)
    F = np.array([[idx[v] for v in f] for f in kept])
    bnd = np.array([idx[v] for v in seq])
    isb = np.zeros(n, bool); isb[bnd] = True
    inner = np.where(~isb)[0]; m = len(inner); pin = {v: i for i, v in enumerate(inner)}
    if disk:
        # disk only: the link of r is just the disk's outline, evenly spaced on the curve; the
        # inside starts as a plain Tutte drawing of the disk. Nothing about r or its TC is used.
        nbd = defaultdict(set)
        for a, b, c in F:
            nbd[a] |= {b, c}; nbd[b] |= {a, c}; nbd[c] |= {a, b}
        for sign in (-1.0, 1.0):
            s0 = sign * np.arange(k) / k * 3.0
            Pb = curve(s0, bulge)
            bx = np.zeros(n); by = np.zeros(n); bx[bnd] = Pb[:, 0]; by[bnd] = Pb[:, 1]
            rows, cols, vals = [], [], []; rx, ry = np.zeros(m), np.zeros(m)
            for v in inner:
                i = pin[v]; rows.append(i); cols.append(i); vals.append(float(len(nbd[v])))
                for w in nbd[v]:
                    if isb[w]: rx[i] += bx[w]; ry[i] += by[w]
                    else: rows.append(i); cols.append(pin[w]); vals.append(-1.0)
            lu = spla.splu(sp.csc_matrix((vals, (rows, cols)), shape=(m, m)))
            X0 = bx.copy(); Y0 = by.copy(); X0[inner] = lu.solve(rx); Y0[inner] = lu.solve(ry)
            if _tri(X0, Y0, F).sum() > 0: break
    else:
        ref = np.array([tpl[v] for v in V])
        # stage 2a: boundary on the curve, by arc length along the template's link (same order).
        # Faces come out CCW when the link runs the way it does in the template.
        Pl = ref[bnd]; seg = np.linalg.norm(np.roll(Pl, -1, axis=0) - Pl, axis=1)
        cum = np.r_[0, np.cumsum(seg)[:-1]] / seg.sum() * 3.0
        # orientation of the template link (signed area) decides the direction along the curve
        sa = 0.5 * np.sum(Pl[:, 0] * np.roll(Pl[:, 1], -1) - np.roll(Pl[:, 0], -1) * Pl[:, 1])
        s0 = cum if sa > 0 else -cum
        # stage 2b: Tutte with mean-value weights taken from the template (all positive -> planar)
        rot = defaultdict(dict)
        for a, b, c in F:
            rot[a][b] = c; rot[b][c] = a; rot[c][a] = b
        def ang(p, q1, q2):
            d1, d2 = ref[q1] - p, ref[q2] - p
            return math.atan2(d1[0] * d2[1] - d1[1] * d2[0], d1 @ d2)
        Pb = curve(s0, bulge)
        bx = np.zeros(n); by = np.zeros(n); bx[bnd] = Pb[:, 0]; by[bnd] = Pb[:, 1]
        rows, cols, vals = [], [], []; rx, ry = np.zeros(m), np.zeros(m)
        for v in inner:
            nxt = rot[v]; prv = {w2: w for w, w2 in nxt.items()}
            p = ref[v]; W = {}
            for w, w2 in nxt.items():
                a1, a2 = ang(p, prv[w], w), ang(p, w, w2)
                W[w] = (math.tan(a1 / 2) + math.tan(a2 / 2)) / max(np.linalg.norm(ref[w] - p), 1e-300)
            fl = 0.01 * max(W.values())
            i = pin[v]; tot = 0.0
            for w, wt in W.items():
                wt = max(wt, fl); tot += wt
                if isb[w]: rx[i] += wt * bx[w]; ry[i] += wt * by[w]
                else: rows.append(i); cols.append(pin[w]); vals.append(-wt)
            rows.append(i); cols.append(i); vals.append(tot)
        lu = spla.splu(sp.csc_matrix((vals, (rows, cols)), shape=(m, m)))
        X0 = bx.copy(); Y0 = by.copy(); X0[inner] = lu.solve(rx); Y0[inner] = lu.solve(ry)
    A0 = _tri(X0, Y0, F)
    if A0.min() <= 0:                                # numerical safety: fall back on the template
        raise RuntimeError(f'start not planar ({(A0 <= 0).sum()} faces)')
    # stage 3: even out the faces; inner vertices free, boundary vertices slide along the curve
    a_ideal = A0.sum() / len(F)
    # springs: every edge has rest length l0 = side of an equilateral triangle of area a_ideal;
    # energy (L/l0)^2 + (l0/L)^2 per edge (2 at rest), times `elastic`
    l0sq = 4 * a_ideal / math.sqrt(3) if rest is None else rest ** 2   # rest: absolute rest length
    Eu = np.array(sorted({(min(p, q), max(p, q)) for a, b, c in F for p, q in ((a, b), (b, c), (c, a))}))
    c4 = 4 * math.sqrt(3)
    a_, b_, c_ = F[:, 0], F[:, 1], F[:, 2]
    def unpack(z):
        X = X0.copy(); Y = Y0.copy(); X[inner] = z[:m]; Y[inner] = z[m:2 * m]
        ss = s0 if pin_outline else z[2 * m:]
        P = curve(ss, bulge); X[bnd] = P[:, 0]; Y[bnd] = P[:, 1]
        return X, Y, ss
    def energy(z, grad=True):
        X, Y, ss = unpack(z)
        A = _tri(X, Y, F)
        if A.min() <= 0: return np.inf, None
        Q = ((X[a_] - X[b_]) ** 2 + (Y[a_] - Y[b_]) ** 2 + (X[b_] - X[c_]) ** 2 + (Y[b_] - Y[c_]) ** 2
             + (X[c_] - X[a_]) ** 2 + (Y[c_] - Y[a_]) ** 2)
        E = np.sum(A / a_ideal + a_ideal / A) + shape * np.sum(Q / (c4 * A))
        if elastic:
            DX = X[Eu[:, 0]] - X[Eu[:, 1]]; DY = Y[Eu[:, 0]] - Y[Eu[:, 1]]
            Lsq = DX ** 2 + DY ** 2
            E += elastic * np.sum(Lsq / l0sq + l0sq / Lsq)
        if not grad: return E, None
        dA = 1 / a_ideal - a_ideal / A ** 2 - shape * Q / (c4 * A ** 2)
        dQ = shape / (c4 * A)
        gX = np.zeros(n); gY = np.zeros(n)
        for p, q, o in ((a_, b_, c_), (b_, c_, a_), (c_, a_, b_)):
            np.add.at(gX, p, dA * 0.5 * (Y[q] - Y[o]) + dQ * 2 * (2 * X[p] - X[q] - X[o]))
            np.add.at(gY, p, dA * 0.5 * (X[o] - X[q]) + dQ * 2 * (2 * Y[p] - Y[q] - Y[o]))
        h = 1e-6
        dP = (curve(ss + h, bulge) - curve(ss - h, bulge)) / (2 * h)
        if elastic:
            k = elastic * 2 * (1 / l0sq - l0sq / Lsq ** 2)
            np.add.at(gX, Eu[:, 0], k * DX); np.add.at(gX, Eu[:, 1], -k * DX)
            np.add.at(gY, Eu[:, 0], k * DY); np.add.at(gY, Eu[:, 1], -k * DY)
        if pin_outline: return E, np.r_[gX[inner], gY[inner]]
        return E, np.r_[gX[inner], gY[inner], gX[bnd] * dP[:, 0] + gY[bnd] * dP[:, 1]]
    def report(z, it):
        X, Y, _ = unpack(z); A = _tri(X, Y, F)
        print(f'it {it}: mean |log(A/a)| = {np.mean(np.abs(np.log(A / a_ideal))):.3f}')
    z = np.r_[X0[inner], Y0[inner]] if pin_outline else np.r_[X0[inner], Y0[inner], s0]; its = 0
    final_shape = shape
    for sh in list(warm) + [final_shape]:
        shape = sh
        z, k_ = _lbfgs(energy, z, iters, report if verbose else None); its += k_
    X, Y, _ = unpack(z)
    A = _tri(X, Y, F)
    L = Layout({v: (X[idx[v]], Y[idx[v]]) for v in V})
    L.skip = {frozenset(f) for f in faces if r in f}
    L.spread = float(np.mean(np.abs(np.log(A / A.mean()))))
    L.iterations = its
    return L


def base_edges(info):
    """base rung (p0, c0) of every non-root TC: the first face a TC emits is (p0, p1, c0)."""
    seen, out = set(), []
    for f, t, kind in info['code']['rec']['faces']:
        if t != 0 and t not in seen and kind == '0':
            seen.add(t); out.append((f[0], f[2]))
    return out


def check_area_layout(faces, L):
    """(number of flipped or flat faces, array of face areas) for the drawn faces"""
    A = []
    for f in faces:
        if frozenset(f) in L.skip: continue
        (x1, y1), (x2, y2), (x3, y3) = (L[v] for v in f)
        A.append(0.5 * ((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)))
    A = np.array(A)
    return int((A <= 0).sum()), A


def plot_area(faces, L, info, color='depth', cmap='viridis', edge_width=0.3, base_width=2.0,
              size=10, dpi=200, out='tct_area.png', title=None):
    cm = plt.get_cmap(cmap)
    depths = [info['fdepth'][frozenset(f)] for f in faces if frozenset(f) not in L.skip]
    lo, hi = min(depths), max(depths)
    polys, cols = [], []
    for f in faces:
        key = frozenset(f)
        if key in L.skip: continue
        polys.append([L[v] for v in f])
        if color == 'depth':
            cols.append(cm((info['fdepth'][key] - lo) / max(1, hi - lo)))
        elif color == 'kind':
            cols.append({'0': (0.55, 0.55, 0.55, 1), '1': (0.85, 0.85, 0.85, 1), 'T': (1, 1, 1, 1)}[info['fkind'][key]])
        else:
            cols.append(color(f, info))
    fig, ax = plt.subplots(figsize=(size, size))
    ax.add_collection(PolyCollection(polys, facecolors=cols, edgecolors='k', linewidths=edge_width))
    segs = [[L[a], L[b]] for a, b in base_edges(info)]
    ax.add_collection(LineCollection(segs, colors='k', linewidths=base_width, capstyle='round'))
    xs = [p[0] for p in L.values()]; ys = [p[1] for p in L.values()]
    pad = 0.01
    ax.set_xlim(min(xs) - pad, max(xs) + pad); ax.set_ylim(min(ys) - pad, max(ys) + pad)
    ax.set_aspect('equal'); ax.axis('off')
    if title: ax.set_title(title)
    fig.savefig(out, dpi=dpi, bbox_inches='tight'); plt.close(fig)
    return out


LEVEL_HUES = ((0.60, 0.75, 0.32, 0.68),     # blue:   hue, saturation, darkest, lightest
              (0.14, 0.95, 0.45, 0.70))     # yellow


def tc_colours(info, cmap=None, spread=0.22, alternate=False):
    """Colour per TC: the depth colour, made slightly lighter or darker for each TC at the same
    depth, in left-to-right tree order (spread = largest change in lightness)."""
    import colorsys
    kids, dep = info['tc_children'], info['tc_depth']
    hi = max(dep.values())
    order = []
    def walk(t):
        order.append(t)
        for c in kids.get(t, []): walk(c)
    import sys; sys.setrecursionlimit(max(10000, sys.getrecursionlimit()))
    walk(0)
    level = defaultdict(list)
    for t in order: level[dep[t]].append(t)
    col = {}
    for d, ts in level.items():
        k = len(ts)
        if alternate:                               # odd depths blue, even depths yellow
            h, s_, lo, hi_l = LEVEL_HUES[(d - 1) % 2]
            for i, t in enumerate(ts):
                l = (lo + hi_l) / 2 if k == 1 else lo + (hi_l - lo) * i / (k - 1)
                col[t] = (*colorsys.hls_to_rgb(h, l, s_), 1.0)
            continue
        base = cmap((d - 1) / max(1, hi - 1))
        h, l, s_ = colorsys.rgb_to_hls(*base[:3])
        for i, t in enumerate(ts):
            dl = 0.0 if k == 1 else spread * (i / (k - 1) - 0.5)
            col[t] = (*colorsys.hls_to_rgb(h, min(0.92, max(0.08, l + dl)), s_), 1.0)
    return col


def _tree_axes(ax, info, cmap, hi, tcol=None):
    """TC tree on ax: node size ~ lining length, colour = depth (same scale as the faces),
    the root TC (not drawn in the graph) as an open circle."""
    par, dep, kids = info['tc_parent'], info['tc_depth'], info['tc_children']
    x = {}; counter = [0]
    def place(t):
        ch = kids.get(t, [])
        if not ch: x[t] = counter[0]; counter[0] += 1
        else:
            for c in ch: place(c)
            x[t] = sum(x[c] for c in ch) / len(ch)
    import sys; sys.setrecursionlimit(max(10000, sys.getrecursionlimit()))
    place(0)
    segs = [[(x[par[t]], -dep[par[t]]), (x[t], -dep[t])] for t in x if par[t] is not None]
    ax.add_collection(LineCollection(segs, colors='k', linewidths=0.4))
    ts = [t for t in x if t != 0]
    ax.scatter([x[t] for t in ts], [-dep[t] for t in ts], s=[6 + 3 * info['tc_lining'][t] for t in ts],
               c=[tcol[t] if tcol else cmap((dep[t] - 1) / max(1, hi - 1)) for t in ts], zorder=3,
               edgecolors='k', linewidths=0.3)
    ax.scatter([x[0]], [-1], s=6 + 3 * info['tc_lining'][0], facecolors='white', edgecolors='k',
               linewidths=0.6, zorder=3)
    ax.set_xlim(-1, max(counter[0], 1)); ax.set_ylim(-max(dep.values()) - 1, 0)
    ax.axis('off')


def plot_with_tree(faces, L, info, out='tct_area_tree.png', cmap='viridis', edge_width=0.3,
                   base_width=2.0, z_color='#d62728', size=10, dpi=200, title=None, shade_siblings=False,
                   alternate=False):
    """Left: the drawing (root TC left out). Faces coloured by TC depth, MOP faces (terminal faces
    of the Y-dissections) white, base edges (p0, c0) bold, Z-vertices and edges walked twice
    by a childside walk red. Right: the TC tree in the same colours."""
    cm = plt.get_cmap(cmap)
    hi = max(info['tc_depth'].values())
    tcol = tc_colours(info, cm, alternate=alternate) if (shade_siblings or alternate) else None
    polys, cols = [], []
    for f in faces:
        key = frozenset(f)
        if key in L.skip: continue
        polys.append([L[v] for v in f])
        if info['fkind'][key] == 'T': cols.append((1, 1, 1, 1))
        elif tcol: cols.append(tcol[info['ftc'][key]])
        else: cols.append(cm((info['fdepth'][key] - 1) / max(1, hi - 1)))
    fig = plt.figure(figsize=(size * 1.9, size))
    ax = fig.add_axes([0.0, 0.0, 0.52, 0.94]); at = fig.add_axes([0.55, 0.05, 0.44, 0.84])
    ax.add_collection(PolyCollection(polys, facecolors=cols, edgecolors='k', linewidths=edge_width))
    Z = info.get('zverts', set())
    zz = set()
    for a, b, c in faces:
        if frozenset((a, b, c)) in L.skip: continue
        for u, w in ((a, b), (b, c), (c, a)):
            pass                                     # (edges between two Z-vertices: no longer marked)
    zz |= info.get('zedges', set())                  # edges walked twice by a childside walk
    ax.add_collection(LineCollection([[L[u], L[w]] for u, w in map(tuple, zz)], colors=z_color,
                                     linewidths=max(1.0, 3 * edge_width), zorder=3))
    ax.add_collection(LineCollection([[L[a], L[b]] for a, b in base_edges(info)], colors='k',
                                     linewidths=base_width, capstyle='round', zorder=4))
    zs = [L[v] for v in Z if v in L]
    if zs: ax.scatter([p[0] for p in zs], [p[1] for p in zs], s=10, c=z_color, zorder=5, linewidths=0)
    xs = [p[0] for p in L.values()]; ys = [p[1] for p in L.values()]
    ax.set_xlim(min(xs) - 0.01, max(xs) + 0.01); ax.set_ylim(min(ys) - 0.01, max(ys) + 0.01)
    ax.set_aspect('equal'); ax.axis('off')
    _tree_axes(at, info, cm, hi, tcol)
    at.set_title('TC tree (open circle: root TC, not drawn)', fontsize=11)
    if title: fig.suptitle(title, fontsize=14, y=0.99)
    fig.savefig(out, dpi=dpi, bbox_inches='tight'); plt.close(fig)
    return out


def draw_graph(ax, faces, L, info, edge_width=0.3, base_width=1.6, z_color='#d62728', zdot=6):
    """the drawing alone (blue/yellow levels, sibling shades, MOP white, base edges, Z red) on ax"""
    tcol = tc_colours(info, alternate=True)
    polys, cols = [], []
    for f in faces:
        key = frozenset(f)
        if key in L.skip: continue
        polys.append([L[v] for v in f])
        cols.append((1, 1, 1, 1) if info['fkind'][key] == 'T' else tcol[info['ftc'][key]])
    ax.add_collection(PolyCollection(polys, facecolors=cols, edgecolors='k', linewidths=edge_width))
    Z = info.get('zverts', set()); zz = set(info.get('zedges', set()))
    for a, b, c in faces:
        if frozenset((a, b, c)) in L.skip: continue
        for u, w in ((a, b), (b, c), (c, a)):
            pass                                     # (edges between two Z-vertices: no longer marked)
    ax.add_collection(LineCollection([[L[u], L[w]] for u, w in map(tuple, zz)], colors=z_color,
                                     linewidths=max(0.8, 3 * edge_width), zorder=3))
    ax.add_collection(LineCollection([[L[a], L[b]] for a, b in base_edges(info)], colors='k',
                                     linewidths=base_width, capstyle='round', zorder=4))
    zs = [L[v] for v in Z if v in L]
    if zs: ax.scatter([p[0] for p in zs], [p[1] for p in zs], s=zdot, c=z_color, zorder=5, linewidths=0)
    xs = [p[0] for p in L.values()]; ys = [p[1] for p in L.values()]
    ax.set_xlim(min(xs) - 0.01, max(xs) + 0.01); ax.set_ylim(min(ys) - 0.01, max(ys) + 0.01)
    ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    for sp_ in ax.spines.values(): sp_.set_visible(False)
