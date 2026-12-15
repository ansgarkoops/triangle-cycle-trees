import sys, time, random, math, numpy as np
from enum_tri import all_triangulations
from test_all import mirror
from tct import third_map
from lazy3 import encode3
from worst3 import cost, W0
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from adversary import flip
from families import cone

def worst_small(N, W):
    for n in range(4, N + 1):
        w = 0
        for f in all_triangulations(n):
            for g in (f, mirror(f)):
                for d in third_map(g): w = max(w, cost(encode3(g, *d)['log'], W))
        print(f"  n={n:2d}: worst {w:5.1f} bits ({w/n:.2f}/vertex)   Edgebreaker {4*n-9} ({(4*n-9)/n:.2f})", flush=True)

def climb3(faces, W, steps, rng, ndarts=4, temp=0.5):
    darts = rng.sample(list(third_map(faces)), ndarts)
    sc = lambda F, D: max(cost(encode3(F, *d)['log'], W) for d in D)
    cur = sc(faces, darts); best = (cur, faces)
    for _ in range(steps):
        f = rng.choice(faces); i = rng.randrange(3); g = flip(faces, f[i], f[(i + 1) % 3])
        if g is None: continue
        T = third_map(g); dl = [d for d in darts if d in T] or rng.sample(list(T), ndarts)
        s = sc(g, dl)
        if s >= cur or rng.random() < math.exp((s - cur) / temp):
            faces, cur, darts = g, s, dl
            if cur > best[0]: best = (cur, faces)
    allw = max(cost(encode3(best[1], *d)['log'], W) for d in third_map(best[1]))
    return allw, best[1]

if __name__ == '__main__':
    W = W0
    print('exact worst case, all triangulations, all darts, both orientations:')
    worst_small(10, W)
    rng = random.Random(1); nr = np.random.default_rng(1)
    for n in (60, 120, 240):
        t = time.time(); res = []
        for start in ('uniform', 'stacked', 'nested'):
            f = flip_mix(sphere_hull(n, nr), 30 * n, rng) if start == 'uniform' else stacked(n, rng) if start == 'stacked' else nested_triangles(n // 3)
            m = len({v for x in f for v in x})
            w, g = climb3(f, W, (40 if n < 240 else 60) * m, rng)
            res.append(f"{start} {w/m:.2f}")
        print(f"adversarial n~{n}: " + ', '.join(res) + f"   (Edgebreaker {4-9/n:.2f})  [{time.time()-t:.0f}s]", flush=True)
    for style in ('fan', 'zigzag', 'balanced'):
        f = cone(255, style); w = max(cost(encode3(f, *d)['log'], W) for d in third_map(f))
        print(f"cone over {style} 255-gon: worst root {w/256:.2f} bits/vertex (Edgebreaker 3.96)")
