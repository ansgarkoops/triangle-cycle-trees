"""E3: (a) every vertex-free ball becomes a tetrahedron tree (stacked ball on occurrences) after cutting
e = #interior edges faces; can the cut faces be chosen one per interior edge (face contains its edge)?
(b) recipes: fan from max-degree apex vs. peel-degree-3-then-fan vs. optimum."""
import sys, itertools
from collections import Counter, defaultdict
from balls import *

def dual(T, B):
    inc = defaultdict(list)
    for i, t in enumerate(T):
        for f in tet_faces(t): inc[f].append(i)
    return {f: tuple(v) for f, v in inc.items() if len(v) == 2}

def is_tree(n, edges):
    par = list(range(n))
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in edges:
        a, b = find(a), find(b)
        if a == b: return False
        par[a] = b
    return len(edges) == n - 1

def sdr_cut(T, B):
    D = dual(T, B); IE = sorted(interior_edges(T, B), key=sorted)
    assert len(D) - (len(T) - 1) == len(IE)             # cycle rank of dual graph = #interior edges
    opts = [[f for f in D if e <= f] for e in IE]
    for ch in itertools.product(*opts):
        if len(set(ch)) < len(ch): continue
        if is_tree(len(T), [D[f] for f in D if f not in ch]): return dict(zip(IE, ch))
    return None

def fan_cut(F, v):
    """canonical cut for the fan v*D: join every interior vertex of D to the boundary of D by a BFS forest"""
    T = cone(F, v); D = [f for f in F if v not in f]
    bd = set().union(*[f for f in F if v in f]) - {v}
    adj = defaultdict(set)
    for e in edges_of(D):
        a, b = e; adj[a].add(b); adj[b].add(a)
    par = {}; seen = set(bd); q = sorted(bd)
    while q:
        x = q.pop(0)
        for y in sorted(adj[x]):
            if y not in seen: seen.add(y); par[y] = x; q.append(y)
    cut = {fs((v, u, p)) for u, p in par.items()}
    Dl = dual(T, F)
    assert cut <= set(Dl) and len(cut) == len(interior_edges(T, F))
    return is_tree(len(T), [Dl[f] for f in Dl if f not in cut])

def peel_fan(F):
    F = set(F)
    while len(F) > 4:
        d = degrees(F); v = min((v for v in d if d[v] == 3), default=None)
        if v is None: break
        st = [f for f in F if v in f]; F -= set(st); F.add(fs(set().union(*st) - {v}))
    d = degrees(F); return len(d) - 1 - max(d.values())

if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    NF = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    for n in range(5, N + 1):
        tot = fail = 0; fanfail = 0; g1 = Counter(); g2 = Counter()
        for F in spheres(n):
            d = degrees(F)
            for v in d: fanfail += not fan_cut(F, v)
            if n <= NF:
                for T in fillings(F):
                    tot += 1; fail += sdr_cut(T, F) is None
            pf = peel_fan(F); m = min_flips(F, pf); g2[pf - m] += 1; g1[n - 1 - max(d.values()) - m] += 1
        print(f"n={n}: fan cuts not giving a tree: {fanfail};  fan-min hist {dict(sorted(g1.items()))}; "
              f"peel+fan-min hist {dict(sorted(g2.items()))}"
              + (f"; all fillings {tot}, without one-face-per-interior-edge tree cut: {fail}" if n <= NF else ""), flush=True)
