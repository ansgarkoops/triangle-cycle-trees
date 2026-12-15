"""Open problem 4: ONE arbitrary (near-uniform) triangulation, n = 1000, every root dart."""
import random, time, numpy as np
from tct import third_map
from gen import sphere_hull, flip_mix
from test_all import check_triangulation
from test_lazy import check as check_lazy
from coverage import ALL
rng = random.Random(2026); nr = np.random.default_rng(2026)
n = 1000; f = flip_mix(sphere_hull(n, nr), 100 * n, rng)
darts = list(third_map(f)); t = time.time(); seen = set()
for i, (r, v0) in enumerate(darts):
    a = check_triangulation(f, r, v0, two_pass=(i % 30 == 0))
    b = check_lazy(f, r, v0)
    seen |= {k[5:] for k, v in list(a['stats'].items()) + list(b['stats'].items()) if k.startswith('case:') and v}
print(f'one graph, n={n}: {len(darts)} root darts, eager + lazy round trips OK, '
      f'{len(darts)//30 + 1} with the literal two-pass check  [{time.time()-t:.0f}s]')
print(f'cases covered: {len(seen)}/{len(ALL)}; missing: {sorted(ALL - seen)}; extra: {sorted(seen - ALL)}')
