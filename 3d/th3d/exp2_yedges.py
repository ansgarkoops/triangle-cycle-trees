"""E2: can prescribed Y-edges (real edges between lining vertices through the interior) be part of a
vertex-free filling?  For every sphere n<=7 and every set R of non-edges: is there a vertex-free ball
containing R?  If not, is there a ball with 1 or 2 interior vertices containing R (so R can really occur)?"""
import sys, itertools
from collections import Counter
from balls import *
N = int(sys.argv[1]) if len(sys.argv) > 1 else 7
for n in range(5, N + 1):
    for si, F in enumerate(spheres(n)):
        E = edges_of(F); V = sorted(set().union(*F))
        non = [fs(e) for e in itertools.combinations(V, 2) if fs(e) not in E]
        fl = fillings(F)
        real = {fs(interior_edges(T, F)) for T in fl}          # exact interior-edge sets
        down = set()
        for r in real:
            for k in range(len(r) + 1):
                for s in itertools.combinations(sorted(r, key=sorted), k): down.add(fs(s))
        bad = [R for k in range(1, len(non) + 1) for R in map(fs, itertools.combinations(non, k)) if R not in down]
        minimal = [R for R in bad if not any(Q < R for Q in bad)]
        deg = sorted(degrees(F).values())
        print(f"n={n} sphere#{si} degs={deg} non-edges={len(non)} fillings={len(fl)} "
              f"max e={max(map(len, real))} Y-sets not vertex-free-realisable={len(bad)} minimal={len(minimal)}"
              f" sizes={dict(Counter(map(len, minimal)))}", flush=True)
        if n <= 6:
            for R in minimal[:3]:
                for ni in (1, 2):
                    w = fillings(F, nint=ni, require=R, limit=1, max_tets=4 * n)
                    print("    minimal bad set", [tuple(sorted(e)) for e in R], f"with {ni} interior vertices:",
                          "REALISABLE " + str(sorted(map(sorted, w[0]))) if w else "none", flush=True)
                    if w: break
