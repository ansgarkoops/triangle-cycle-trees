"""Step 3: search for triangulations that make the fixed code long (flip hill-climbing
with a little annealing).  Objective: bits/vertex of a fixed code, root dart chosen by the
adversary among a sample of darts (worst over the sample)."""
import sys, random, math, time
import numpy as np
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from tct import third_map
from worst import record, price

def flip(faces, a, b):
    T = third_map(faces); c, d = T[(a, b)], T[(b, a)]
    adj_c = {w for f in faces if c in f for w in f}
    if c == d or d in adj_c: return None
    out = [f for f in faces if not ({a, b} <= set(f))]
    return out + [(a, d, c), (b, c, d)]

def score(faces, code, darts):
    return max(price(record(faces, r, v0), code) for r, v0 in darts)

def climb(faces, code, steps, rng, ndarts=4, temp=0.3):
    n = len({v for f in faces for v in f})
    darts = rng.sample(list(third_map(faces)), ndarts)
    cur = score(faces, code, darts); best = (cur, faces)
    for it in range(steps):
        f = rng.choice(faces); i = rng.randrange(3); a, b = f[i], f[(i + 1) % 3]
        g = flip(faces, a, b)
        if g is None: continue
        dl = [(r, v0) for r, v0 in darts if (r, v0) in third_map(g)] or rng.sample(list(third_map(g)), ndarts)
        s = score(g, code, dl)
        if s >= cur or rng.random() < math.exp((s - cur) / temp):
            faces, cur, darts = g, s, dl
            if cur > best[0]: best = (cur, faces)
    # final: worst over ALL darts of the best graph
    allw = max(price(record(best[1], r, v0), code) for r, v0 in third_map(best[1]))
    return allw, best[1]

if __name__ == '__main__':
    code = sys.argv[1] if len(sys.argv) > 1 else 'C'
    rng = random.Random(1); nr = np.random.default_rng(1)
    for n in (30, 60, 120):
        t = time.time(); res = []
        for start in ('uniform', 'stacked', 'nested'):
            if start == 'uniform': f = flip_mix(sphere_hull(n, nr), 30 * n, rng)
            elif start == 'stacked': f = stacked(n, rng)
            else: f = nested_triangles(n // 3)
            m = len({v for x in f for v in x})
            w0 = max(price(record(f, r, v0), code) for r, v0 in third_map(f))
            w, g = climb(f, code, 40 * m, rng)
            res.append(f"{start}: start {w0/m:.2f} -> {w/m:.2f}")
        print(f"code {code} n~{n}: " + ' | '.join(res) + f"  (Edgebreaker {4 - 9/n:.2f})  [{time.time()-t:.0f}s]", flush=True)
