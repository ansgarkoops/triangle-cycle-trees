"""Neighbour query with per-TC blocks: symbols that must be decoded to list N(v):
   the block introducing v, the block(s) that introduced its lining (to name lining vertices),
   and every block whose lining contains v."""
import random, numpy as np
from lazy_instr import encode_lazy_instr as enc
from gen import sphere_hull, flip_mix, stacked
rng = random.Random(4); nr = np.random.default_rng(4)
for kind in ('uniform', 'delaunay', 'stacked'):
    n = 10000; f = sphere_hull(n, nr)
    if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
    if kind == 'stacked': f = stacked(n, rng)
    r, v0, _ = rng.choice(f); c = enc(f, r, v0)
    st = [m[1] for m in c['region_meta']] + [len(c['syms'])]
    size = [st[i + 1] - st[i] for i in range(len(st) - 1)]
    owner = c['region_intro']                       # vertex -> block index (-1 = root TC)
    on_lining = {}
    for b, P in enumerate(c['region_lin']):
        for v in P: on_lining.setdefault(v, []).append(b)
    def cost(v):
        b = owner[v]; blocks = set(on_lining.get(v, []))
        if b >= 0:
            blocks.add(b)
            blocks |= {owner[u] for u in c['region_lin'][b] if owner[u] >= 0}
        return sum(size[x] for x in blocks)
    costs = sorted(cost(v) for v in c['label'])
    tot = len(c['syms'])
    print(f'{kind:8s} n={n}: blocks {len(size)}, decode per neighbour query: median {costs[len(costs)//2]} symbols '
          f'({costs[len(costs)//2]/tot:.2%} of the code), 90% {costs[int(.9*len(costs))]}, max {costs[-1]} ({costs[-1]/tot:.1%})')
