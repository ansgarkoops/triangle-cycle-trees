import random, time
from collections import Counter
from gen3 import flipmix, check_manifold, bfs_dist
from analysis3 import summary
from checks3 import lower_link_excess
st = Counter(); t0 = time.time()
for seed in range(400):
    n = random.Random(seed).choice([8, 9, 10, 12, 14, 16, 20])
    T = flipmix(n, random.Random(seed)); check_manifold(T); st['spheres'] += 1
    roots = sorted({v for t in T for v in t}); goodroots = 0; inclass = 0; free = 0
    for r in roots:
        c, lv = summary(T, r)
        sph = all(p['genus'] == 0 for L in lv for p in L['pockets'])
        st['rooted pairs'] += 1
        if sph:
            st['rooted pairs with all-ball pockets'] += 1; inclass += 1
            M = lower_link_excess(T, bfs_dist(T, r))
            if M > 0: st['  ... of which forcing far steps'] += 1
            else: free += 1
    if inclass == len(roots): st['spheres all-ball for every root'] += 1
    if inclass and free == 0: st['spheres where every all-ball root forces far steps'] += 1
    if time.time() - t0 > 500: break
for k, v in st.items(): print(f"{k}: {v}")
