"""E6: canonical recipes for the X-filling of a sphere lining, against the optimum (min_flips).
 fan      : cone from a maximum-degree vertex                       X-edges = n-1-maxdeg
 split+fan: cut along all separating triangles (auxiliary X-faces) into 4-connected pieces and K4s,
            fan every piece from a maximum-degree vertex."""
import sys, itertools
from collections import Counter, defaultdict
from balls import *

def split(F):
    F = set(F); E = edges_of(F); V = sorted(set().union(*F))
    adj = defaultdict(set)
    for e in E:
        a, b = e; adj[a].add(b); adj[b].add(a)
    for a in V:
        for b in adj[a]:
            if b < a: continue
            for c in adj[a] & adj[b]:
                tri = fs((a, b, c))
                if c > b and tri not in F:
                    # flood faces on one side of the 3-cycle
                    e2f = defaultdict(list)
                    for f in F:
                        for e in itertools.combinations(sorted(f), 2): e2f[fs(e)].append(f)
                    cyc = {fs((a, b)), fs((b, c)), fs((a, c))}
                    start = next(iter(F)); side = {start}; st = [start]
                    while st:
                        f = st.pop()
                        for e in itertools.combinations(sorted(f), 2):
                            if fs(e) in cyc: continue
                            for g in e2f[fs(e)]:
                                if g not in side: side.add(g); st.append(g)
                    return split(side | {tri}) + split((F - side) | {tri})
    return [F]

def split_fan(F):
    tot = 0
    for G in split(F):
        d = degrees(G); tot += len(d) - 1 - max(d.values())
    return tot

N = int(sys.argv[1]) if len(sys.argv) > 1 else 10
for n in range(4, N + 1):
    S = spheres(n); h = Counter(); g1 = Counter(); g2 = Counter(); nst = 0; worst = 0
    for F in S:
        d = degrees(F); fan = n - 1 - max(d.values()); sf = split_fan(F)
        m = min_flips(F, sf); assert (m == 0) == is_stacked(F)
        nst += m == 0; h[m] += 1; g1[fan - m] += 1; g2[sf - m] += 1
    print(f"n={n} spheres={len(S)} stacked={nst} min X-edges hist={dict(sorted(h.items()))} "
          f"fan-min={dict(sorted(g1.items()))} split+fan-min={dict(sorted(g2.items()))}", flush=True)
