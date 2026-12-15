# eager_split_check.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Check that the eager TC tree (tct.py) is the level tree of the BFS distance:
for every k >= 2, the TCs whose introduced vertices are at distance k correspond one-to-one to the
components of G[{v : d(v) >= k}] (each component's level-k vertices are exactly I(T) for one TC T)."""
import os
import sys, random
from collections import deque, defaultdict
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from tct import encode
from enum_tri import all_triangulations
from gen import sphere_hull, flip_mix, stacked, nested_triangles

def check(faces, r, v0):
    code = encode(faces, r, v0)
    nb = defaultdict(set)
    for a, b, c in faces:
        for u, v in ((a, b), (b, c), (c, a)): nb[u].add(v); nb[v].add(u)
    d = {r: 0}; q = deque([r])
    while q:
        u = q.popleft()
        for v in nb[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    tc = code['tc_of']; K = max(d.values()); ntc = 0
    intro = defaultdict(set)
    for v, t in tc.items(): intro[t].add(v)
    for k in range(2, K + 1):
        S = {v for v in d if d[v] >= k}; seen = set(); comps = 0; tcs_k = set()
        for s in S:
            if s in seen: continue
            comp = {s}; st = [s]; seen.add(s)
            while st:
                u = st.pop()
                for w in nb[u]:
                    if w in S and w not in seen: seen.add(w); comp.add(w); st.append(w)
            comps += 1
            lev = {v for v in comp if d[v] == k}
            ts = {tc[v] for v in lev}
            assert len(ts) == 1, ('component split over TCs', k, ts)
            t = ts.pop(); assert intro[t] == lev, ('TC introduces outside component', k)
            assert t not in tcs_k; tcs_k.add(t)
        ntc += comps
        assert {t for t, vs in intro.items() if all(d[v] == k for v in vs)} == tcs_k, ('extra TC at depth', k)
    return ntc

def darts(faces):
    for a, b, c in faces:
        for x, y in ((a, b), (b, c), (c, a)): yield x, y

tot = 0
nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
for n in range(4, nmax + 1):
    cnt = 0
    for faces in all_triangulations(n):
        for r, v0 in darts(faces):
            check(faces, r, v0); cnt += 1
    print(f'n={n}: {cnt} rooted runs OK'); tot += cnt
random.seed(1); import numpy as np; R = np.random.default_rng(1)
for gname, g in (('hull', lambda: sphere_hull(300, R)), ('flip', lambda: flip_mix(sphere_hull(300, R), 3000, random.Random(2))), ('stacked', lambda: stacked(300, random.Random(3))), ('nested', lambda: nested_triangles(40))):
    for i in range(5):
        faces = g(); fs = list(faces); a, b, c = fs[random.randrange(len(fs))]
        check(fs, a, b)
    print(gname, 'OK')
print('total exhaustive', tot)
