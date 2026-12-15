# test_uniform.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Exactness check of ps_sampler: compare sampled graph frequencies with the number of rooted versions
(4E / |Aut|) of every plantri triangulation, and the total with the Poulalhon-Schaeffer count."""
import os
import sys, random, subprocess
from math import factorial
from collections import Counter
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from enum_tri import read_planar_code
from ps_sampler import sample


def succ_map(faces):
    s = {}
    for a, b, c in faces:
        s[(a, b)] = c; s[(b, c)] = a; s[(c, a)] = b
    return s          # around vertex a: after neighbour b comes s[(a,b)]


def code(faces, u, v, s):
    lab = {u: 0, v: 1}; order = [u, v]; out = []; par = {v: u}
    i = 0
    while i < len(order):
        x = order[i]; first = v if x == u else par[x]
        y = first; row = []
        while True:
            if y not in lab:
                lab[y] = len(order); order.append(y); par[y] = x
            row.append(lab[y]); y = s[(x, y)]
            if y == first: break
        out.append(tuple(row)); i += 1
    return tuple(out)


def rootings(faces):
    codes = set()
    for F in (faces, [(a, c, b) for a, b, c in faces]):
        s = succ_map(F)
        for (a, b) in s: codes.add(code(F, a, b, s))
    return codes


for N, S in ((6, 20000), (7, 34000), (8, 40000)):
    m = N - 2
    T = 2 * factorial(4 * m - 3) // (factorial(m) * factorial(3 * m - 1))
    out = subprocess.run(['plantri', str(N)], capture_output=True).stdout
    import io
    graphs = list(read_planar_code(io.BytesIO(out)))
    weights = {}; canon = {}
    for g in graphs:
        R = rootings(g); c = min(R); weights[c] = len(R)
    tot = sum(weights.values())
    rng = random.Random(7); cnt = Counter()
    for _ in range(S):
        cnt[min(rootings(sample(N, rng)))] += 1
    chi = sum((cnt[c] - S * w / tot) ** 2 / (S * w / tot) for c, w in weights.items())
    print(f'N={N}: {len(graphs)} graphs, rooted total {tot} vs formula {T}; unknown samples {sum(v for c, v in cnt.items() if c not in weights)}; chi2={chi:.1f} on {len(graphs)-1} df')
    for c, w in sorted(weights.items(), key=lambda x: -x[1]):
        print(f'   expected {S*w/tot:8.1f}  observed {cnt[c]}')
