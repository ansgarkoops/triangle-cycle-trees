import random, numpy as np, time
from lazy import encode_lazy, decode_lazy
from tct import third_map
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from enum_tri import all_triangulations
from test_all import bfs, mirror, valid

def check(f, r, v0):
    c = encode_lazy(f, r, v0); d = decode_lazy(c); lab = c['label']
    assert {frozenset(lab[v] for v in x) for x in f} == {frozenset(x) for x in d}, 'decode mismatch'
    assert decode_lazy.ctx == c['ctx']
    dist = bfs(f, r); assert all(c['depth'][v] == dist[v] for v in dist), 'depth != distance'
    return c

if __name__ == '__main__':
    import sys
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    for n in range(4, nmax + 1):
        t = time.time(); k = 0
        for f in all_triangulations(n):
            for g in (f, mirror(f)):
                for (r, v0) in third_map(g): check(g, r, v0); k += 1
        print(f'lazy n={n}: {k} rooted runs OK [{time.time()-t:.0f}s]', flush=True)
    rng = random.Random(5); nr = np.random.default_rng(5)
    for _ in range(150):
        n = rng.choice([20, 80, 300]); kind = rng.choice('hfs')
        f = sphere_hull(n, nr)
        if kind == 'f': f = flip_mix(f, 30 * n, rng)
        if kind == 's': f = stacked(n, rng)
        check(f, *rng.choice(f)[:2])
    for m in (2, 5, 40): check(nested_triangles(m), 0, 1)
    print('lazy random OK')
