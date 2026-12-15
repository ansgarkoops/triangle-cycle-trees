# gen.py  version 1  (2026-11-26)
import random, math
import numpy as np
from scipy.spatial import ConvexHull
from tct_rec import third_map


def sphere_hull(n, rng):
    """Delaunay-like triangulation: convex hull of random points on the sphere."""
    P = rng.normal(size=(n, 3)); P /= np.linalg.norm(P, axis=1)[:, None]
    H = ConvexHull(P)
    faces = []
    for (a, b, c), eq in zip(H.simplices, H.equations):
        nrm = np.cross(P[b] - P[a], P[c] - P[a])
        if np.dot(nrm, eq[:3]) < 0: b, c = c, b
        faces.append((int(a), int(b), int(c)))
    return faces


def flip_mix(faces, steps, rng):
    """random edge flips (symmetric proposals) -> approx. uniform triangulation"""
    faces = set(faces)
    T = third_map(faces)
    edges = list({(min(u, v), max(u, v)) for (u, v) in T})
    adj = {}
    for (u, v) in T: adj.setdefault(u, set()).add(v)
    for _ in range(steps):
        i = rng.randrange(len(edges)); a, b = edges[i]
        c, d = T[(a, b)], T[(b, a)]
        if c == d or d in adj[c]: continue
        f1 = next(f for f in ((a, b, c), (b, c, a), (c, a, b)) if f in faces)
        f2 = next(f for f in ((b, a, d), (a, d, b), (d, b, a)) if f in faces)
        faces.discard(f1); faces.discard(f2)
        faces.add((a, d, c)); faces.add((b, c, d))
        for (x, y) in ((a, b), (b, c), (c, a), (b, a), (a, d), (d, b)): T.pop((x, y), None)
        for f in ((a, d, c), (b, c, d)):
            x, y, z = f; T[(x, y)] = z; T[(y, z)] = x; T[(z, x)] = y
        adj[a].discard(b); adj[b].discard(a); adj[c].add(d); adj[d].add(c)
        edges[i] = (min(c, d), max(c, d))
    return list(faces)


def stacked(n, rng):
    """Apollonian / stacked triangulation: every inserted vertex creates a separating triangle"""
    faces = {(0, 1, 2), (0, 2, 3), (0, 3, 1), (1, 3, 2)}
    for v in range(4, n):
        f = rng.choice(sorted(faces)); faces.discard(f)
        a, b, c = f
        faces |= {(a, b, v), (b, c, v), (c, a, v)}
    return list(faces)


def nested_triangles(m):
    """m nested triangles, consecutive ones joined by an octahedral band"""
    faces = [(0, 1, 2)]
    for i in range(m - 1):
        a, b, c = 3 * i, 3 * i + 1, 3 * i + 2
        A, B, C = a + 3, b + 3, c + 3
        faces += [(a, A, b), (b, A, B), (b, B, c), (c, B, C), (c, C, a), (a, C, A)]
    t = 3 * (m - 1)
    faces.append((t, t + 2, t + 1))
    return faces
