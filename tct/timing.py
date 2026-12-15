import time, random, numpy as np
from tct import encode, decode
from gen import sphere_hull, nested_triangles, stacked
rng = random.Random(0)
for name, mk in (('nested', lambda n: nested_triangles(n // 3)), ('delaunay', lambda n: sphere_hull(n, np.random.default_rng(n))), ('stacked', lambda n: stacked(n, rng))):
    for n in (3000, 12000, 48000):
        f = mk(n); t = time.time(); c = encode(f, *f[0][:2]); te = time.time() - t
        t = time.time(); decode(c); td = time.time() - t
        print(f"{name:9s} n={n:6d} encode {te*1e6/n:6.1f} us/vertex  decode {td*1e6/n:6.1f} us/vertex  depth={max(c['depth'].values())}", flush=True)
