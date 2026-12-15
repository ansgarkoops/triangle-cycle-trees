"""Which local cases does ONE large arbitrary graph reach, compared with the exhaustive suite?"""
import random, numpy as np
from collections import Counter
from tct import encode, third_map
from lazy import encode_lazy
from gen import sphere_hull, flip_mix, stacked
from enum_tri import all_triangulations
from test_all import mirror

def cases(f, r, v0):
    a = encode(f, r, v0).get('stats'); b = encode_lazy(f, r, v0)['stats']
    return {k[5:] for k, v in list(a.items()) + list(b.items()) if k.startswith('case:') and v}

ALL = set()
for n in range(4, 11):
    for f in all_triangulations(n):
        for g in (f, mirror(f)):
            for (r, v0) in third_map(g): ALL |= cases(g, r, v0)
rng = random.Random(9); nr = np.random.default_rng(9)
for _ in range(60):
    n = rng.choice([50, 300]); f = sphere_hull(n, nr)
    f = rng.choice([f, flip_mix(f, 30 * n, rng), stacked(n, rng)])
    ALL |= cases(f, *rng.choice(f)[:2])
print('distinct cases seen anywhere:', len(ALL))
n = 1000
for name, f in (('uniform n=1000', flip_mix(sphere_hull(n, nr), 60 * n, rng)),
                ('delaunay n=1000', sphere_hull(n, nr)), ('stacked n=1000', stacked(n, rng))):
    for trial in range(3):
        got = cases(f, *rng.choice(f)[:2])
        print(f'{name} root #{trial+1}: {len(got)}/{len(ALL)} cases; missing: {sorted(ALL - got)}')
