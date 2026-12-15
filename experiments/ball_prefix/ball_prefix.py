# ball_prefix.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Ball-prefix experiment: how much of each code must be decoded before the decoder holds the
complete k-hop neighbourhood of the root, i.e. every face incident to a vertex at graph distance
<= k from r (so every vertex of the k-ball has its full star and exact adjacency).
  python3 ball_prefix.py [n=10000] [roots=6]
Coders, all from the same root (dart (r, v0); Edgebreaker starts on the root face):
  TCT  lazy2 (prefix through layer k is exactly this set -- asserted)
  AD   valence coder, adaptive conquest (valence_baseline, focus='ad')
  TG   valence coder, Touma-Gotsman conquest
  EB   Edgebreaker CLERS order (optimistic: assumes every decoded face is fully known at once,
       although a real Edgebreaker decoder resolves S offsets only later)
Reported: prefix length needed (faces, as % of all faces) and overhead = prefix / target size."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
import sys, random, statistics as st
from collections import deque
from graphs2 import bench_graph, KINDS
from lazy2 import tct_run
from model2 import Model
from edgebreaker import corner_table
from valence_baseline import valence_run, Recorder as VRec
from test_all import mirror


def eb_order(faces, start):
    """the CLERS traversal of edgebreaker.clers, returning face indices in decoding order"""
    V, O = corner_table(faces)
    n_ = lambda c: 3 * (c // 3) + (c % 3 + 1) % 3
    p_ = lambda c: 3 * (c // 3) + (c % 3 + 2) % 3
    r_ = lambda c: O[n_(c)]; l_ = lambda c: O[p_(c)]
    M = set(); U = set(); order = [start]
    c = 3 * start
    M |= {V[c], V[n_(c)], V[p_(c)]}; U.add(start)
    stack = [O[c]]
    while stack:
        c = stack.pop()
        while True:
            if c // 3 not in U: U.add(c // 3); order.append(c // 3)
            if V[c] not in M: M.add(V[c]); c = r_(c)
            elif r_(c) // 3 in U:
                if l_(c) // 3 in U: break
                c = l_(c)
            elif l_(c) // 3 in U: c = r_(c)
            else: stack.append(l_(c)); c = r_(c)
    return [frozenset(faces[t]) for t in order]


def dist(faces, r):
    nb = {}
    for a, b, c in faces:
        for u, v in ((a, b), (b, c), (c, a)): nb.setdefault(u, set()).add(v); nb.setdefault(v, set()).add(u)
    d = {r: 0}; q = deque([r])
    while q:
        u = q.popleft()
        for v in nb[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    return d


def needed(order, key, K):
    """order: faces (frozensets of real vertices) in decoding order; key(face) = min vertex distance.
    returns for k = 0..K the prefix length that contains every face with key <= k"""
    last = [0] * (K + 1)
    for i, fc in enumerate(order):
        k = key(fc)
        if k <= K: last[k] = i + 1
    out = []; m = 0
    for k in range(K + 1): m = max(m, last[k]); out.append(m)
    return out


def run(f, r, v0, K):
    d = dist(f, r); key = lambda fc: min(d[v] for v in fc)
    tgt = [sum(1 for x in f if key(frozenset(x)) <= k) for k in range(K + 1)]
    c = tct_run(Model(mode='kt'), f, r, v0); real = c['real']
    tct = [frozenset(real[v] for v in x) for x in c['faces']]
    res = {'TCT': needed(tct, key, K)}
    assert res['TCT'] == tgt, 'TCT prefix is not exactly the ball'
    for fo, name in (('ad', 'AD'), ('tg', 'TG')):
        c = valence_run(VRec(), f, r, v0, focus=fo); inv = {v: k for k, v in c['lab'].items()}
        res[name] = needed([frozenset(inv[v] for v in x) for x in c['faces']], key, K)
    w = next(x for x in f if (x[0], x[1]) == (r, v0) or (x[1], x[2]) == (r, v0) or (x[2], x[0]) == (r, v0))
    res['EB'] = needed(eb_order(f, f.index(w)), key, K)
    return tgt, res


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    tries = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    for kind in KINDS:
        f0, r0, v00 = bench_graph(kind, n); rng = random.Random(3)
        ecc = max(dist(f0, r0).values())
        ks = sorted({1, 2, 3, 5, 8, 12, 20, 30} | {ecc // 4, ecc // 2})
        ks = [k for k in ks if k < ecc]
        K = max(ks); acc = {k: {c: [] for c in ('TCT', 'AD', 'TG', 'EB')} for k in ks}; tsz = {k: [] for k in ks}
        for i in range(tries):
            g = mirror(f0) if i % 2 else f0
            r, v0, _ = (r0, v00, None) if i == 0 else rng.choice(g)
            tgt, res = run(g, r, v0, K)
            for k in ks:
                tsz[k].append(tgt[k])
                for cdr in acc[k]: acc[k][cdr].append(res[cdr][k])
        F = len(f0)
        print(f'\n{kind}, n = {n}, {tries} roots, root eccentricity ~{ecc}.  Prefix needed for the complete k-hop neighbourhood:')
        print(f"{'k':>3s} {'ball faces':>11s} | " + ' | '.join(f'{c:>16s}' for c in ('TCT', 'AD', 'TG', 'EB (optimistic)')))
        for k in ks:
            t = st.mean(tsz[k])
            cells = []
            for cdr in ('TCT', 'AD', 'TG', 'EB'):
                m = st.mean(acc[k][cdr]); ov = st.mean(a / b for a, b in zip(acc[k][cdr], tsz[k]))
                cells.append(f'{100*m/F:5.1f}%  x{ov:6.2f}')
            print(f'{k:3d} {100*t/F:10.2f}% | ' + ' | '.join(f'{c:>16s}' for c in cells), flush=True)
