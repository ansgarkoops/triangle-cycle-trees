import random, time, numpy as np
from minimax5 import features, cost_f, climb, worst_dart
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from families import cone
x = np.load('minimax5_theta.npy'); th, lr = x[:-1], x[-1]
rng = random.Random(21); nr = np.random.default_rng(21)
for n in (60, 120, 240):
    t = time.time(); best = 0
    for start in ('uniform', 'stacked'):
        f = flip_mix(sphere_hull(n, nr), 30 * n, rng) if start == 'uniform' else stacked(n, rng)
        g = climb(f, th, lr, 30 * n, rng)
        c, _ = worst_dart(g, th, lr); best = max(best, c)
    print(f"n={n}: adversarial worst {best:.1f} bits = {best/n:.3f} bits/vertex; Edgebreaker {4*n-9} = {4-9/n:.3f}  [{time.time()-t:.0f}s]", flush=True)
for style in ('fan', 'balanced'):
    f = cone(255, style); c, _ = worst_dart(f, th, lr)
    print(f"cone over {style} 255-gon: {c/256:.3f} bits/vertex (Edgebreaker {4-9/256:.3f})")
c, _ = worst_dart(nested_triangles(80), th, lr); print(f"nested triangles n=240: {c/240:.3f}")
