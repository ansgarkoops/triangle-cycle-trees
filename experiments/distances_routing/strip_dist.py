# strip_dist.py  version 1.0  (2026-12-08: distances inside one TC from its word; checked against BFS)
import random
from collections import deque

def strip(word):
    """vertices ('p',i), ('c',j); edges of the TC strip built from its word (base rung p0-c0)"""
    i = j = 0; E = {(('p', 0), ('c', 0))}
    for b in word:
        if b == '0': E |= {(('p', i), ('p', i + 1)), (('p', i + 1), ('c', j))}; i += 1
        else:        E |= {(('c', j), ('c', j + 1)), (('p', i), ('c', j + 1))}; j += 1
    G = {}
    for u, v in E: G.setdefault(u, set()).add(v); G.setdefault(v, set()).add(u)
    return G

def bfs(G, s):
    d = {s: 0}; q = deque([s])
    while q:
        u = q.popleft()
        for v in G[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    return d

def sweep(word, start='p'):
    """the rule: each face's new vertex gets 1 + the smaller distance of its rung ends"""
    dp, dc = (0, 1) if start == 'p' else (1, 0)
    D = {('p', 0): dp, ('c', 0): dc}; i = j = 0
    for b in word:
        m = min(dp, dc) + 1
        if b == '0': i += 1; dp = m; D[('p', i)] = m
        else:        j += 1; dc = m; D[('c', j)] = m
    return D

def along_one_side(word):
    """the naive count: stay on your own side"""
    return word.count('0'), word.count('1')

random.seed(1); bad = 0
for t in range(200000):
    w = ''.join(random.choice('01') for _ in range(random.randint(1, 30)))
    for s in 'pc':
        G = strip(w); B = bfs(G, (s, 0)); S = sweep(w, s)
        bad += any(B[v] != S[v] for v in S)
print('mismatches with BFS:', bad)
w = '11011'
print(w, 'c0 -> c4 along childside:', w.count('1'), ' shortest:', sweep(w, 'c')[('c', 4)])
