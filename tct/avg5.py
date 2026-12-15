import random, sys, math, numpy as np
from lazy5 import encode5 as encode4
from measure2 import KT
from gen import sphere_hull, flip_mix, stacked
def kt_bits(log):
    m = KT(8); pop = KT(2); bits = 0.0
    for e in log:
        if e[0] == 'root': bits += 2 * int(math.log2(e[1])) + 1; continue
        opts, sym = e[1], e[-1]
        m.code((e[0], opts, e[2] if e[0] == 'ring' and False else None), sym[0])
        if False:
            b, q = e[2], sym[1]
            for j in range(1, b):
                stop = q == j; pop.code((min(j, 4),), stop)
                if stop: break
    return bits + m.bits + pop.bits
n = 10000
for kind in ('uniform', 'hull', 'stacked'):
    rng = random.Random(n); nr = np.random.default_rng(n)
    f = sphere_hull(n, nr)
    if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
    if kind == 'stacked': f = stacked(n, rng)
    r, v0, _ = rng.choice(f)
    print(f"{kind:8s} n={n}: lazy5 (fully offset-free, DFS) KT {kt_bits(encode4(f, r, v0)['log'])/n:.3f} bits/vertex", flush=True)
