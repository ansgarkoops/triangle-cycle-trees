"""Check Theorem 11 (code W <= 11n - 24) on every run, and report how close graphs get."""
import random, numpy as np
from enum_tri import all_triangulations
from test_all import mirror
from tct import third_map
from worst import record, priceW
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from families import cone
worst = 0; runs = 0
def chk(f, r, v0, n):
    global worst, runs
    b = priceW(record(f, r, v0)); runs += 1
    assert b <= 11 * n - 24, (n, b)
    worst = max(worst, b / n)
for n in range(4, 11):
    for f in all_triangulations(n):
        for g in (f, mirror(f)):
            for d in third_map(g): chk(g, *d, n)
print(f'exhaustive n=4..10: {runs} runs, bound holds; worst {worst:.2f} bits/vertex')
rng = random.Random(4); nr = np.random.default_rng(4); worst = 0; runs = 0
for _ in range(150):
    n = rng.choice([50, 200, 800]); f = sphere_hull(n, nr)
    f = rng.choice([f, flip_mix(f, 30 * n, rng), stacked(n, rng)])
    chk(f, *rng.choice(f)[:2], n)
for L in (63, 255):
    for st in ('fan', 'zigzag', 'balanced'):
        f = cone(L, st)
        for d in list(third_map(f))[::7]: chk(f, *d, L + 1)
chk(nested_triangles(100), 0, 1, 300)
print(f'random + cones + nested: {runs} runs, bound holds; worst {worst:.2f} bits/vertex')
