"""E1: all triangulated spheres with n vertices: stacked?  fan (cone) cost?  minimum number of X-edges?"""
import sys, time
from collections import Counter
from balls import *
N = int(sys.argv[1]) if len(sys.argv) > 1 else 9
NF = int(sys.argv[2]) if len(sys.argv) > 2 else 7      # exhaustive filling enumeration up to here
for n in range(4, N + 1):
    t0 = time.time(); S = spheres(n)
    nst = 0; hist = Counter(); gap = Counter(); nfill = 0; nonshell = 0; mism = 0; maxfill = 0
    for F in S:
        d = degrees(F); cb = n - 1 - max(d.values())
        st = is_stacked(F); nst += st
        m = min_flips(F, cb)
        assert m is not None and (m == 0) == st
        hist[m] += 1; gap[cb - m] += 1
        if n <= NF:
            fl = fillings(F); nfill += len(fl); maxfill = max(maxfill, len(fl))
            assert fl
            for T in fl:
                e = len(interior_edges(T, F)); assert len(T) == n - 3 + e
                assert len(interior_faces(T, F)) == len(T) + e - 1
                if shelling(T, F) is None: nonshell += 1
            if min(len(interior_edges(T, F)) for T in fl) != m: mism += 1
        # cone from every vertex is a valid filling
        for v in d:
            T = cone(F, v); assert is_manifold(T, set(F)) and len(interior_edges(T, F)) == n - 1 - d[v]
    print(f"n={n} spheres={len(S)} stacked={nst} min#X-edges hist={dict(sorted(hist.items()))} "
          f"fan(maxdeg)-min hist={dict(sorted(gap.items()))}"
          + (f" | all fillings={nfill} (max {maxfill}/sphere) nonshellable={nonshell} minmismatch={mism}" if n <= NF else "")
          + f"  [{time.time()-t0:.0f}s]", flush=True)
