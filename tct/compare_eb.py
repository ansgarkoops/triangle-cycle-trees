import random, sys, numpy as np
from edgebreaker import clers
from lazy import encode_lazy
from measure_lazy import lazy_total
from measure import adaptive
from gen import sphere_hull, flip_mix, stacked
n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
for kind in ('uniform', 'hull', 'stacked'):
    rng = random.Random(n); nr_ = np.random.default_rng(n)
    f = sphere_hull(n, nr_)
    if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
    if kind == 'stacked': f = stacked(n, rng)
    r, v0, _ = rng.choice(f)
    s = clers(f, 0)
    raw = sum(1 if x == 'C' else 3 for x in s) / n
    eb = {k: adaptive(s, k) / n for k in (0, 1, 2, 3, 4, 6)}
    lz = sum(lazy_total(encode_lazy(f, r, v0)).values()) / n
    print(f"{kind:8s} n={n}: Edgebreaker raw {raw:.3f}, KT order-k {' '.join(f'{k}:{v:.3f}' for k,v in eb.items())} | TCT lazy-Y {lz:.3f}", flush=True)
