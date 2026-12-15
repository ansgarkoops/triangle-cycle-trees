import random, numpy as np
from tct import encode, third_map
from gen import sphere_hull, flip_mix
rng = random.Random(2026); nr = np.random.default_rng(2026)
n = 1000; f = flip_mix(sphere_hull(n, nr), 100 * n, rng)      # same graph as one_big.py
ROOT = {'root degree 3', 'root degree >=4', 'root link has Y-chords', 'root has >=2 pockets'}
per = []
for (r, v0) in third_map(f):
    st = encode(f, r, v0)['stats']
    per.append(((r, v0), {k[5:] for k, v in st.items() if k.startswith('case:') and v and k[5:] in ROOT}, ))
verts = {}
for (r, v0), s in per: verts.setdefault(r, set()).update(s)
freq = {c: sum(c in s for s in verts.values()) / len(verts) for c in ROOT}
print('fraction of root VERTICES showing each root-level case:', {k: round(v, 3) for k, v in freq.items()})
# random roots needed until all 4 root-level cases (and so all 32) are seen
trials = []
vs = list(verts)
for t in range(2000):
    rng.shuffle(vs); seen = set(); k = 0
    while seen != ROOT: seen |= verts[vs[k]]; k += 1
    trials.append(k)
trials.sort()
print('random root vertices needed: median', trials[len(trials)//2], ' 95%', trials[int(.95*len(trials))], ' max', trials[-1])
