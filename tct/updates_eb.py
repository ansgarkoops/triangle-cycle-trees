import random, numpy as np
from edgebreaker import clers
from updates import insert_vertex, flip
from gen import sphere_hull, flip_mix
def reuse(s, t):
    p = 0
    while p < min(len(s), len(t)) and s[p] == t[p]: p += 1
    q = 0
    while q < min(len(s), len(t)) - p and s[-1 - q] == t[-1 - q]: q += 1
    return (p + q) / len(t)
rng = random.Random(8); nr = np.random.default_rng(8)
for kind in ('uniform', 'delaunay'):
    n = 3000; f = sphere_hull(n, nr)
    if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
    a, b = [], []
    for _ in range(12):
        start = f[0]; s = clers(f, 0)
        g = insert_vertex(f, rng.choice(f[1:]), 10 ** 6); g = [start] + [x for x in g if x != start]
        a.append(reuse(s, clers(g, 0)))
        while True:
            x = rng.choice(f[1:]); h = flip(f, x[0], x[1])
            if h and start in h: break
        h = [start] + [y for y in h if y != start]
        b.append(reuse(s, clers(h, 0)))
    a.sort(); b.sort()
    print(f'{kind:8s} Edgebreaker code reused (common prefix+suffix): insert median {a[6]:.1%} worst {a[0]:.1%}; flip median {b[6]:.1%} worst {b[0]:.1%}')
