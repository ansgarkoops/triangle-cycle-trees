"""E7: the unique n=8 filling found by exp1 that is locally a manifold with sphere boundary but has no
shelling: is it a ball at all?  (orientability by propagating orientations across interior faces)"""
import itertools
from balls import *
from exp3_cut import dual

def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]: s = -s
    return s

def orientable(T, B):
    T = [tuple(sorted(t)) for t in T]; D = dual([fs(t) for t in T], B)
    sign = {0: 1}; st = [0]; nb = {}
    for f, (i, j) in D.items(): nb.setdefault(i, []).append((j, f)); nb.setdefault(j, []).append((i, f))
    while st:
        i = st.pop()
        for j, f in nb.get(i, []):
            # induced orientation of f from sorted tet i: (-1)^position of the omitted vertex
            si = (-1) ** T[i].index(next(v for v in T[i] if v not in f))
            sj = (-1) ** T[j].index(next(v for v in T[j] if v not in f))
            want = -sign[i] * si * sj            # induced orientations on the shared face must be opposite
            if j not in sign: sign[j] = want; st.append(j)
            elif sign[j] != want: return False
    return True

for si, F in enumerate(spheres(8)):
    for T in fillings(F):
        if shelling(T, F) is None:
            E = edges_of(T)
            print(f"sphere#{si} degrees {sorted(degrees(F).values())}: non-shellable filling with {len(T)} tets, "
                  f"{len(E)} edges (K8 has 28), orientable: {orientable(T, F)}")
            print("   tets:", sorted(tuple(sorted(t)) for t in T), flush=True)
print("done")
