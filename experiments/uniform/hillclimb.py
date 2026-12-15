# hillclimb.py  version 1.1  (2026-12-13: relative paths for the public release)
"""python3 hillclimb.py max|min STEPS SEED -> climb_<dir>_<seed>.json
Start from an exactly uniform triangulation with n = 100 and a fixed root, then try random edge flips and keep
a flip whenever the paper's TCT coder gets more (max) or less (min) expensive. Records the trajectory and the
final graph."""
import os
import sys, json, random
from collections import defaultdict
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct')); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '.'))
from ps_sampler import sample, check
from coder_bits import tct_bpv

mode, STEPS, SEED = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
N = 100; rng = random.Random(SEED)
faces = set(sample(N, rng))


def darts(F):
    d = {}
    for t in F:
        a, b, c = t
        for x, y in ((a, b), (b, c), (c, a)): d[(x, y)] = t
    return d


def flip(F, rng):
    D = darts(F); deg = defaultdict(int)
    for (x, y) in D: deg[x] += 1
    while True:
        (a, b), F1 = rng.choice(list(D.items()))
        F2 = D[(b, a)]
        c = next(v for v in F1 if v not in (a, b)); d = next(v for v in F2 if v not in (a, b))
        if deg[a] > 3 and deg[b] > 3 and (c, d) not in D:
            G = set(F); G -= {F1, F2}; G |= {(c, a, d), (d, b, c)}
            return G


def cost(F, r):
    v0 = next(y for (x, y) in darts(F) if x == r)
    return tct_bpv(list(F), r, v0)


r = rng.randrange(N)
cur = cost(faces, r); traj = [cur]; acc = 0
for s in range(STEPS):
    G = flip(faces, rng); c = cost(G, r)
    if (c >= cur) if mode == 'max' else (c <= cur):
        faces, cur = G, c; acc += 1
    traj.append(cur)
check(list(faces), N)
json.dump(dict(mode=mode, seed=SEED, root=r, accepted=acc, traj=traj, faces=sorted(faces)), open(f'climb_{mode}_{SEED}.json', 'w'))
print(mode, SEED, 'start %.3f end %.3f accepted %d' % (traj[0], cur, acc))
