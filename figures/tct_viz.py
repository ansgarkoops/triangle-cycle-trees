"""Helpers for drawing triangulations and their Triangle-Cycle Trees.

    from tct_viz import *
    faces, P = hull_graph(2000, seed=1)          # faces + 3D points on the sphere
    r, v0, _ = faces[0]
    info = analyse(faces, r, v0)                  # TCs, depths, face kinds, tree
    pos = sphere_layout(P, r, faces)            # or tutte_layout(faces, info)
    plot(faces, pos, info, color='depth', out='demo.png')

Everything is plain Python + numpy/scipy/matplotlib, so it is easy to restyle.
"""
import math, random
from collections import defaultdict
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection

import tct_rec
from gen import sphere_hull, flip_mix, stacked, nested_triangles


# ----------------------------------------------------------------- graphs
def hull_graph(n, seed=0):
    """Delaunay-like triangulation: convex hull of n random points on the sphere.
    Returns (faces, P) with P the 3D points (useful for a geometric layout)."""
    rng = np.random.default_rng(seed)
    P = rng.normal(size=(n, 3)); P /= np.linalg.norm(P, axis=1)[:, None]
    from scipy.spatial import ConvexHull
    H = ConvexHull(P)
    faces = []
    for (a, b, c), eq in zip(H.simplices, H.equations):
        nrm = np.cross(P[b] - P[a], P[c] - P[a])
        if np.dot(nrm, eq[:3]) < 0: b, c = c, b
        faces.append((int(a), int(b), int(c)))
    return faces, P


def uniform_graph(n, seed=0):
    """Near-uniform random triangulation (hull + many random flips). No geometry: use tutte_layout."""
    faces, _ = hull_graph(n, seed)
    return flip_mix(faces, 60 * n, random.Random(seed))


def stacked_graph(n, seed=0):
    """Random stacked triangulation (repeatedly insert a vertex in a face)."""
    return stacked(n, random.Random(seed))


def nested_graph(m):
    """m nested triangles (deep, thin: depth about m)."""
    return nested_triangles(m)


def octahedron():
    return [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 1), (5, 2, 1), (5, 3, 2), (5, 4, 3), (5, 1, 4)]


# ----------------------------------------------------------------- TCT data
def analyse(faces, r, v0):
    """Run the TCT encoder and collect everything worth drawing.

    Returns a dict:
      vdepth[v]  depth of vertex v (= graph distance from r)
      vtc[v]     index of the TC that introduced v (0 = root TC)
      ftc[f]     TC index of face f (frozenset); terminal faces get the TC that sealed them
      fkind[f]   '0' / '1' (TC faces) or 'T' (terminal face)
      fdepth[f]  depth of the TC owning the face (T0 = 1)
      tc_parent, tc_depth, tc_lining, tc_children, tc_address (Dewey: '' = root, '1', '1.2', ...)
      code       the raw encoder output (symbols, parens, cell bits, stats)
    """
    code = tct_rec.encode(faces, r, v0)
    R = code['rec']
    info = dict(code=code, vdepth=dict(code['depth']), vtc=dict(code['tc_of']))
    info['ftc'] = {frozenset(f): t for f, t, k in R['faces']}
    info['fkind'] = {frozenset(f): k for f, t, k in R['faces']}
    par, dep, lin = {}, {}, {}
    for t, p, d, k, deg in R['tcs']:
        par[t], dep[t], lin[t] = p, d, (k if k else deg)
    kids = defaultdict(list)
    for t in sorted(par):
        if par[t] is not None: kids[par[t]].append(t)
    addr = {0: ''}
    for t in sorted(par):                       # parents come before children
        for i, c in enumerate(kids[t], 1):
            addr[c] = (addr[t] + '.' if addr[t] else '') + str(i)
    info.update(tc_parent=par, tc_depth=dep, tc_lining=lin, tc_children=dict(kids), tc_address=addr)
    info['fdepth'] = {f: dep[t] for f, t in info['ftc'].items()}
    return info


# ----------------------------------------------------------------- layouts
class Layout(dict):
    """vertex -> (x, y); .outer is the face that wraps around everything and .skip a set of faces
    (frozensets) that the projection cannot draw; neither is drawn."""
    outer = None
    skip = ()


def sphere_layout(P, r, faces=None):
    """Azimuthal equal-area projection centred on the root: the whole sphere fits in a disk of
    radius 2, r is in the centre, faces keep their area, and distance from the centre grows with
    the angle from r (so the distance layers become rough rings)."""
    P = np.asarray(P, float)
    z = P[r] / np.linalg.norm(P[r])
    a = np.array([1.0, 0, 0]) if abs(z[0]) < 0.9 else np.array([0, 1.0, 0])
    x = np.cross(z, a); x /= np.linalg.norm(x); y = np.cross(z, x)
    Q = P @ np.stack([x, y, z]).T
    k = np.sqrt(2.0 / np.maximum(1.0 + Q[:, 2], 1e-9))
    L = Layout({v: (k[v] * Q[v, 0], k[v] * Q[v, 1]) for v in range(len(P))})
    if faces is not None:
        # Faces near the antipode would be drawn as long chords across the disk. The projection keeps
        # areas, so a face whose drawn area is far above its true area is one of those: leave it out.
        L.skip = set()
        for f in faces:
            A, B, C = P[list(f)]
            true = 0.5 * np.linalg.norm(np.cross(B - A, C - A))
            (x1, y1), (x2, y2), (x3, y3) = (L[v] for v in f)
            drawn = 0.5 * abs((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1))
            if drawn > 4 * true + 1e-12: L.skip.add(frozenset(f))
    return L


stereo_layout = sphere_layout     # old name


def tutte_layout(faces, info=None, outer=None):
    """Tutte barycentric embedding (always planar). The outer face is the given one, or by default a
    face as far as possible from the root, so the root sits near the middle."""
    V = sorted({v for f in faces for v in f})
    if outer is None:
        if info is not None:
            outer = max(faces, key=lambda f: sum(info['vdepth'][v] for v in f))
        else:
            outer = faces[0]
    idx = {v: i for i, v in enumerate(V)}
    nb = defaultdict(set)
    for a, b, c in faces:
        nb[a] |= {b, c}; nb[b] |= {a, c}; nb[c] |= {a, b}
    n = len(V)
    fixed = {outer[0]: (0.0, 1.0), outer[1]: (-math.sqrt(3) / 2, -0.5), outer[2]: (math.sqrt(3) / 2, -0.5)}
    rows, cols, vals = [], [], []
    bx, by = np.zeros(n), np.zeros(n)
    for v in V:
        i = idx[v]
        if v in fixed:
            rows.append(i); cols.append(i); vals.append(1.0); bx[i], by[i] = fixed[v]
            continue
        rows.append(i); cols.append(i); vals.append(float(len(nb[v])))
        for w in nb[v]:
            rows.append(i); cols.append(idx[w]); vals.append(-1.0)
    A = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    lu = spla.splu(A.tocsc())
    X, Y = lu.solve(bx), lu.solve(by)
    L = Layout({v: (X[idx[v]], Y[idx[v]]) for v in V}); L.outer = tuple(outer)
    return L


def spring_layout(faces, seed=0):
    """networkx spring layout: nice for small graphs, not planar-guaranteed."""
    import networkx as nx
    G = nx.Graph()
    for a, b, c in faces: G.add_edges_from([(a, b), (b, c), (c, a)])
    return nx.spring_layout(G, seed=seed)


# ----------------------------------------------------------------- drawing
def plot(faces, pos, info, color='depth', cmap='viridis', edges=True, edge_width=0.3,
         walks=False, labels=False, size=10, dpi=200, out='tct.png', title=None, clip=None):
    """Draw every face filled by `color`:
         'depth' (TC depth), 'tc' (one colour per TC, random), 'kind' (0-face / 1-face / terminal),
         'parity' (TC depth mod 2) or a function face -> RGBA.
       walks=True draws each TC's childside edges thick; labels=True writes vertex numbers (small graphs).
       clip=(xmin, xmax, ymin, ymax) zooms in."""
    polys, cols = [], []
    cm = plt.get_cmap(cmap)
    maxd = max(info['tc_depth'].values())
    rnd = random.Random(1); tcol = {}
    skip = set(getattr(pos, 'skip', ()))
    if getattr(pos, 'outer', None): skip.add(frozenset(pos.outer))
    for f in faces:
        key = frozenset(f)
        if key in skip: continue
        polys.append([pos[v] for v in f])
        if callable(color):
            cols.append(color(f, info)); continue
        if color == 'depth':
            cols.append(cm((info['fdepth'][key] - 1) / max(1, maxd - 1)))
        elif color == 'tc':
            t = info['ftc'][key]
            if t not in tcol: tcol[t] = cm(rnd.random())
            cols.append(tcol[t])
        elif color == 'kind':
            cols.append({'0': (0.55, 0.55, 0.55, 1), '1': (0.85, 0.85, 0.85, 1), 'T': (1, 1, 1, 1)}[info['fkind'][key]])
        elif color == 'parity':
            cols.append((0.45, 0.45, 0.45, 1) if info['fdepth'][key] % 2 else (0.85, 0.85, 0.85, 1))
    fig, ax = plt.subplots(figsize=(size, size))
    ax.add_collection(PolyCollection(polys, facecolors=cols, edgecolors='k' if edges else 'face',
                                     linewidths=edge_width if edges else 0.05))
    if walks:
        segs = []
        for f in faces:
            if info['fkind'][frozenset(f)] != '1' or frozenset(f) in skip: continue
            t = info['ftc'][frozenset(f)]
            ws = [v for v in f if info['vtc'].get(v) == t]
            if len(ws) == 2: segs.append([pos[ws[0]], pos[ws[1]]])
        ax.add_collection(LineCollection(segs, colors='k', linewidths=edge_width * 4))
    if labels:
        for v, (x, y) in pos.items():
            ax.text(x, y, str(v), ha='center', va='center', fontsize=7,
                    bbox=dict(boxstyle='circle,pad=0.15', fc='white', ec='k', lw=0.5))
    xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]
    if clip: ax.set_xlim(clip[0], clip[1]); ax.set_ylim(clip[2], clip[3])
    else: ax.set_xlim(min(xs), max(xs)); ax.set_ylim(min(ys), max(ys))
    ax.set_aspect('equal'); ax.axis('off')
    if title: ax.set_title(title)
    fig.savefig(out, dpi=dpi, bbox_inches='tight'); plt.close(fig)
    return out


def plot_tree(info, out='tree.png', size=(12, 6), dpi=200, max_depth=None):
    """Draw the TC tree itself (node size ~ lining length), children in discovery order."""
    par, dep, kids = info['tc_parent'], info['tc_depth'], info['tc_children']
    x = {}; counter = [0]
    def place(t):
        ch = [c for c in kids.get(t, []) if max_depth is None or dep[c] <= max_depth]
        if not ch: x[t] = counter[0]; counter[0] += 1
        else:
            for c in ch: place(c)
            x[t] = sum(x[c] for c in ch) / len(ch)
    place(0)
    fig, ax = plt.subplots(figsize=size)
    for t in x:
        if par[t] is not None and par[t] in x:
            ax.plot([x[par[t]], x[t]], [-dep[par[t]], -dep[t]], 'k-', lw=0.4)
    ts = list(x)
    ax.scatter([x[t] for t in ts], [-dep[t] for t in ts], s=[4 + 2 * info['tc_lining'][t] for t in ts],
               c=[dep[t] for t in ts], cmap='viridis', zorder=3, edgecolors='k', linewidths=0.3)
    ax.axis('off'); fig.savefig(out, dpi=dpi, bbox_inches='tight'); plt.close(fig)
    return out


def plantri_graphs(n, plantri='plantri/plantri'):
    """All triangulations with n vertices (n <= ~12), from plantri.
    Build first: cc -O3 -o plantri/plantri plantri/plantri.c"""
    import subprocess, io
    from enum_tri import read_planar_code
    out = subprocess.run([plantri, str(n)], capture_output=True, check=True).stdout
    return list(read_planar_code(io.BytesIO(out)))
