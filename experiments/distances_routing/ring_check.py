# ring_check.py  version 1.0  (2026-12-08: one pass each way round a closed TC vs BFS)
import random
from collections import deque
def ring(word):
    L, K = word.count('0'), word.count('1')
    P = lambda i: ('p', i % L); C = lambda j: ('c', j % K)
    G = {}; add = lambda u, v: (G.setdefault(u, set()).add(v), G.setdefault(v, set()).add(u))
    i = j = 0; add(P(0), C(0))
    for b in word:
        if b == '0': add(P(i), P(i + 1)); add(P(i + 1), C(j)); i += 1
        else: add(C(j), C(j + 1)); add(P(i), C(j + 1)); j += 1
    return G, L, K
def sweep(word, L, K, start, back):
    w = word[::-1] if back else word
    dp, dc = (0, 1) if start == 'p' else (1, 0); D = {('p', 0): dp, ('c', 0): dc}; i = j = 0
    s = -1 if back else 1
    for b in w:
        m = min(dp, dc) + 1
        if b == '0': i += s; dp = m; k = ('p', i % L)
        else: j += s; dc = m; k = ('c', j % K)
        D[k] = min(D.get(k, 99), m)
    return D
def bfs(G, s):
    d = {s: 0}; q = deque([s])
    while q:
        u = q.popleft()
        for v in G[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    return d
random.seed(2); bad = 0; n = 0
for t in range(100000):
    L, K = random.randint(3, 15), random.randint(3, 15)
    w = list('0' * L + '1' * K); random.shuffle(w); w = ''.join(w)
    G, L, K = ring(w)
    for s in 'pc':
        B = bfs(G, (s, 0)); F = sweep(w, L, K, s, False); R = sweep(w, L, K, s, True)
        for v in B:
            n += 1; bad += B[v] != min(F[v], R[v])
print('vertices checked', n, 'mismatches', bad)
