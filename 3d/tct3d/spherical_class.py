"""Two checks for the question 'can the method be expanded when every layer envelops balls?'
(1) Ball-ness is not inherited: a ball pocket with a sphere lining can have a non-ball child.
(2) Inside the class where EVERY pocket has a 2-sphere lining (so every pocket is a ball, by
    Alexander's theorem in S^3), far steps are still forced: M(K, r) = sum_x (c(x) - 1) > 0."""
import random, numpy as np
from collections import Counter
from gen3 import suspension, hull_sphere, octahedron, check_manifold, bfs_dist
from analysis3 import summary
from checks3 import lower_link_excess
from torus3 import heegaard

# (1)
tets, r, _ = heegaard(3, 3, 3)
c, lv = summary(tets, r)
for L in lv:
    for p in L['pockets']:
        print(f"heegaard(3,3,3) level {L['level']}: lining V={p['V']} E={p['E']} F={p['F']} genus={p['genus']} (None = pinched)")

# (2)
def check(tets, roots, name):
    N = len(tets); rows = []
    for r in roots:
        c, lv = summary(tets, r)
        types = Counter('sphere' if p['genus'] == 0 else 'pinched' if p['genus'] is None else f"genus {p['genus']}"
                        for L in lv for p in L['pockets'])
        M = lower_link_excess(tets, bfs_dist(tets, r))
        rows.append((r, dict(types), M))
    allsph = all(set(t) == {'sphere'} for _, t, _ in rows)
    Ms = [m for *_, m in rows]
    print(f"{name}: N={N} tets, roots tried {len(rows)}, every lining a sphere for every root: {allsph}; "
          f"forced far steps M: min {min(Ms)}, max {max(Ms)}  (M/N min {min(Ms)/N:.3f})")

tris, n = octahedron(); T = suspension(tris, n); check_manifold(T)
check(T, range(n + 2), 'suspension of the octahedron (16-cell)')
nr = np.random.default_rng(1)
for m in (20, 100, 400):
    tris, n = hull_sphere(m, nr); T = suspension(tris, n); check_manifold(T)
    check(T, range(0, n, max(1, n // 12)), f'suspension of a random {m}-vertex sphere')
