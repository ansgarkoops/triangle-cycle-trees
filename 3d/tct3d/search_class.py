import random, numpy as np, time
from gen3 import flipmix, stacked, check_manifold, bfs_dist, delaunay_ball
from analysis3 import summary
from checks3 import lower_link_excess
t0 = time.time(); found = []; tried = 0
for seed in range(400):
    n = random.Random(seed).choice([8, 9, 10, 12, 14, 16, 20])
    T = flipmix(n, random.Random(seed))
    nv = check_manifold(T); tried += 1
    roots = sorted({v for t in T for v in t})
    ok_all, Ms = True, []
    for r in roots:
        c, lv = summary(T, r)
        if any(p['genus'] != 0 for L in lv for p in L['pockets']): ok_all = False; break
        Ms.append(lower_link_excess(T, bfs_dist(T, r)))
    if ok_all and min(Ms) > 0:
        found.append((seed, nv, len(T), min(Ms), max(Ms)))
        if len(found) >= 3: break
    if time.time() - t0 > 500: break
print(f"tried {tried} random 3-spheres; found {len(found)} with every pocket a ball for EVERY root and far steps forced for EVERY root")
for s in found: print("  seed %d: %d vertices, %d tetrahedra, forced far steps per root: min %d, max %d" % s)
