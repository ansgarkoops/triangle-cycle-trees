# seqs.py  version 1.0  (2026-12-15): integer sequences from TC trees, over all rooted triangulations with n vertices
"""For every plantri triangulation with n vertices, every root dart (r, v0) and both orientations, keep one
representative of each rooted map (canonical code from the root). For each rooted map compute, two ways:
  A) with the TCT encoder (tct.py): number of TCs, TCs per depth;
  B) independently, from breadth-first distances: TC tree = components of G[V_{>j}] for j >= 1 (Theorem 8).
They must agree. Prints per n: rooted maps, flat trees, chain (path) trees, total TCs, distribution of #TCs,
and the number of unrooted graphs that reach the maximum depth floor((n+1)/3).
usage: python3 seqs.py nmin nmax"""
import sys, subprocess
from collections import Counter, deque
from enum_tri import read_planar_code
from tct import encode


def rotations(faces, mirror):
    """CCW neighbour order around each vertex (or CW if mirror)"""
    nxt = {}
    for a, b, c in faces:
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            nxt[(x, y)] = z          # around x: after y comes z (CCW)
    rot = {}
    for (x, y) in nxt:
        if x in rot: continue
        seq = [y]
        while True:
            z = nxt[(x, seq[-1])]
            if z == y: break
            seq.append(z)
        rot[x] = seq[::-1] if mirror else seq
    return rot


def canon(rot, r, v0):
    lab = {r: 0}; order = [r]; code = []
    first = {r: v0}
    i = 0
    while i < len(order):
        x = order[i]; i += 1
        ns = rot[x]; k = ns.index(first[x]); ns = ns[k:] + ns[:k]
        row = []
        for y in ns:
            if y not in lab:
                lab[y] = len(order); order.append(y); first[y] = x
            row.append(lab[y])
        code.append(tuple(row))
    return tuple(code)


def levels(adj, r):
    d = {r: 0}; q = deque([r])
    while q:
        x = q.popleft()
        for y in adj[x]:
            if y not in d: d[y] = d[x] + 1; q.append(y)
    ecc = max(d.values()); comps = []
    for j in range(1, ecc + 1):
        S = {v for v in d if d[v] > j}; seen = set(); c = 0
        for s in S:
            if s in seen: continue
            c += 1; st = [s]; seen.add(s)
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y in S and y not in seen: seen.add(y); st.append(y)
        comps.append(c)
    return d, ecc, comps          # comps[j-1] = number of TCs at depth j+1


def run(n):
    out = subprocess.run(['./plantri', str(n)], capture_output=True).stdout
    import io
    rooted = flat = chain = total_tc = 0; dist = Counter(); deep_graphs = 0
    bound = (n + 1) // 3
    for faces in read_planar_code(io.BytesIO(out)):
        adj = {}
        for a, b, c in faces:
            for x, y in ((a, b), (b, c), (c, a)):
                adj.setdefault(x, set()).add(y); adj.setdefault(y, set()).add(x)
        lev = {r: levels(adj, r) for r in adj}
        if any(lev[r][1] == bound for r in adj): deep_graphs += 1
        seen = set()
        for mirror in (False, True):
            rot = rotations(faces, mirror)
            mf = faces if not mirror else [(a, c, b) for a, b, c in faces]
            for r in rot:
                for v0 in rot[r]:
                    key = canon(rot, r, v0)
                    if key in seen: continue
                    seen.add(key)
                    d, ecc, comps = lev[r]
                    ntc_b = 1 + sum(comps)
                    code = encode(mf, r, v0)
                    st = code['stats']; ntc_a = st['tc']
                    per = [st[('d', j)] for j in range(2, ecc + 2)]
                    assert ntc_a == ntc_b and per == comps, (ntc_a, ntc_b, per, comps)
                    assert all(code['depth'][v] == d[v] for v in d)
                    rooted += 1; total_tc += ntc_a; dist[ntc_a] += 1
                    if ecc == 1: flat += 1
                    if all(c <= 1 for c in comps): chain += 1
    return dict(n=n, rooted=rooted, flat=flat, chain=chain, total_tc=total_tc,
                dist=dict(sorted(dist.items())), deep=deep_graphs, bound=bound)


if __name__ == '__main__':
    for n in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
        print(run(n), flush=True)
