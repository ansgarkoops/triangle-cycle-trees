import math, random, numpy as np
from collections import Counter
from minimax4 import features, cost_f, climb, worst_dart, SYMS, IDX
from lazy4 import encode4
from tct import third_map
from gen import sphere_hull, flip_mix, stacked
x = np.load('minimax4_theta.npy'); th, lr = x[:-1], x[-1]
rng = random.Random(9); nr = np.random.default_rng(9)
for start in ('uniform', 'stacked'):
    f = flip_mix(sphere_hull(120, nr), 3600, rng) if start == 'uniform' else stacked(120, rng)
    g = climb(f, th, lr, 4000, rng)
    d = max(third_map(g), key=lambda d: cost_f(features(encode4(g, *d)['log']), th, lr))
    log = encode4(g, *d)['log']; n = 120
    cnt = Counter(); bits = Counter(); rho = 1 / (1 + math.exp(-lr))
    for e in log:
        if e[0] == 'root': bits['root'] += 2 * int(math.log2(e[1])) + 1; continue
        F = features([e]); s = e[-1][0]
        cnt[s] += 1
        base = cost_f((F[0], [], 0.0), th, lr); bits[s] += base
        if s == 'P' and e[2] > 1: bits['pop offsets'] += cost_f((Counter(), F[1], 0.0), th, lr)
    tot = sum(bits.values())
    print(f"{start}: {tot/n:.2f} bits/vertex | " + ', '.join(f"{k} x{cnt.get(k,0)}: {bits[k]/n:.2f}" for k in ['N','I','L','H','J','P','T','E','pop offsets','root']))
