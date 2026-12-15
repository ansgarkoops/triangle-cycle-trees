import random, sys, math
from collections import deque, Counter
import numpy as np
from tct import encode, decode, third_map
from gen import sphere_hull, flip_mix, stacked, nested_triangles


def valid(faces):
    T = {}
    for a, b, c in faces:
        for e in ((a, b), (b, c), (c, a)):
            assert e not in T, ("dup directed edge", e); T[e] = 1
    for (u, v) in T: assert (v, u) in T
    n = len({v for f in faces for v in f}); assert len(faces) == 2 * n - 4
    return n


def bfs(faces, r):
    adj = {}
    for a, b, c in faces:
        for u, v in ((a, b), (b, c), (c, a)): adj.setdefault(u, set()).add(v); adj.setdefault(v, set()).add(u)
    d = {r: 0}; q = deque([r])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    return d


def check(faces, rng):
    n = valid(faces)
    a, b, _ = rng.choice(faces)
    code = encode(faces, a, b)
    dec = decode(code)
    lab = code['label']
    want = {frozenset(lab[v] for v in f) for f in faces}
    got = {frozenset(f) for f in dec}
    assert want == got and len(dec) == len(faces), "decode mismatch"
    assert decode.ctx == code['ctx'], "context model not reproducible by decoder"
    dist = bfs(faces, a)
    assert all(code['depth'][v] == dist[v] for v in dist), "depth != distance"
    return n, code


if __name__ == '__main__':
    rng = random.Random(1); nrng = np.random.default_rng(1)
    cnt = Counter()
    for trial in range(300):
        n = rng.choice([5, 6, 8, 12, 20, 50, 100, 300])
        kind = rng.choice(['hull', 'flip', 'stacked'])
        f = sphere_hull(n, nrng)
        if kind == 'flip': f = flip_mix(f, 30 * n, rng)
        if kind == 'stacked': f = stacked(n, rng)
        check(f, rng); cnt[kind] += 1
    for m in (2, 3, 10, 40):
        check(nested_triangles(m), rng); cnt['nested'] += 1
    print("all passed", dict(cnt))
