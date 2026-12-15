# meshes.py  version 1.0  (2026-12-13): closed genus-0 test meshes of the kinds real pipelines produce
"""Four closed genus-0 meshes, about 10,000 vertices each, returned as face lists (a, b, c) on 0..n-1:
  blob      marching cubes of a bumpy star-shaped surface (like a smoothed scan)
  molecule  marching cubes of a union of six spheres in a chain (blends and creases)
  cadbox    marching cubes of a rounded box (flat faces meeting at rounded edges)
  icosphere icosahedron subdivided five times (subdivision surface; all valences 6 but 12 of degree 5)
Each mesh is checked to be a simple triangulation of the sphere (every dart once, Euler, no multi-edges)."""
import os, sys, math
import numpy as np
from skimage.measure import marching_cubes
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../uniform'))
from ps_sampler import check


def _grid(res, span=1.3):
    t = np.linspace(-span, span, res)
    return np.meshgrid(t, t, t, indexing='ij')


def _mc(vol):
    verts, faces, _, _ = marching_cubes(vol, 0.0, allow_degenerate=False)
    used = np.unique(faces); remap = -np.ones(len(verts), int); remap[used] = np.arange(len(used))
    faces = [tuple(int(remap[v]) for v in f) for f in faces]
    return faces, verts[used]


def blob(res):
    X, Y, Z = _grid(res); R = np.sqrt(X**2 + Y**2 + Z**2) + 1e-9
    th = np.arccos(np.clip(Z / R, -1, 1)); ph = np.arctan2(Y, X)
    rad = 0.8 + 0.12 * np.sin(3 * th) * np.cos(4 * ph) + 0.06 * np.cos(5 * th + 2 * ph) + 0.05 * np.sin(7 * ph) * np.sin(th) ** 2
    return _mc(rad - R)


def molecule(res):
    X, Y, Z = _grid(res, 1.5)
    cs = [(-1.0, -0.3, 0.0, .42), (-0.5, 0.15, 0.1, .40), (0.0, -0.1, -0.1, .45),
          (0.5, 0.2, 0.05, .38), (0.95, -0.15, 0.0, .40), (0.2, 0.55, 0.0, .30)]
    d = np.full(X.shape, 1e9)
    for x, y, z, r in cs: d = np.minimum(d, np.sqrt((X - x)**2 + (Y - y)**2 + (Z - z)**2) - r)
    return _mc(-d)


def cadbox(res):
    X, Y, Z = _grid(res); p = 8
    return _mc(1.0 - ((np.abs(X) / 1.0)**p + (np.abs(Y) / 0.7)**p + (np.abs(Z) / 0.45)**p) ** (1 / p))


def icosphere(k=5):
    t = (1 + 5 ** .5) / 2
    V = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t), (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
         (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    V = [np.array(v, float) for v in V]
    for _ in range(k):
        mid = {}; G = []
        def m(a, b):
            key = (min(a, b), max(a, b))
            if key not in mid: mid[key] = len(V); V.append((V[a] + V[b]) / 2)
            return mid[key]
        for a, b, c in F:
            ab, bc, ca = m(a, b), m(b, c), m(c, a)
            G += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        F = G
    return F, np.array(V)


RES = {'blob': 70, 'molecule': 84, 'cadbox': 78}


def mesh(name):
    faces, verts = icosphere(5) if name == 'icosphere' else globals()[name](RES[name])
    n = len(verts); check(faces, n)
    return faces, n


if __name__ == '__main__':
    for name in ('blob', 'molecule', 'cadbox', 'icosphere'):
        f, n = mesh(name)
        deg = np.bincount(np.array(f).ravel())
        print(f'{name:9s} n={n:6d} faces={len(f)} degree min/mean/max {deg.min()}/{deg.mean():.2f}/{deg.max()} share of degree 6: {np.mean(deg == 6):.2f}')
