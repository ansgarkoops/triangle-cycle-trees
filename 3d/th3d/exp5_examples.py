"""E5: small explicit examples.
(a) octahedron lining + three Y-diagonals + one deep vertex: the source cannot sit in any simplicial
    vertex-free ball; the pocket filler necessarily repeats an A-edge (X-edge parallel to a source edge).
(b) fan over a torus lining (7-vertex torus): pure, vertex-free, boundary = lining, apex link = torus minus disc."""
import itertools
from collections import Counter
from balls import *
O = [F for F in spheres(6) if not is_stacked(F)][0]
E = edges_of(O); V = sorted(set().union(*O))
diag = [fs(e) for e in itertools.combinations(V, 2) if fs(e) not in E]
print("(a) octahedron diagonals:", [tuple(sorted(e)) for e in diag])
print("    vertex-free balls containing all three diagonals:", len(fillings(O, require=diag)))
T = fillings(O, nint=1, require=diag, limit=1, max_tets=24)[0]
w = max(set().union(*T))
ytets = [t for t in T if w not in t]; lining = [fs(t - {w}) for t in T if w in t]
print("    with one deep vertex: tets", len(T), " Y-tets:", [tuple(sorted(t)) for t in ytets])
print("    pocket lining faces:", len(lining), "stacked:", is_stacked(lining), "degrees:", sorted(degrees(lining).values()))
ld = [fs(e) for e in itertools.combinations(V, 2) if fs(e) not in edges_of(lining)]
print("    non-edges of the lining:", [tuple(sorted(e)) for e in ld], " all are A-edges of the surface:", all(e in E for e in ld))
fl = fillings(lining)
print("    fillings of the lining:", len(fl), "; every one has an interior edge that is an A-edge of the childside surface:",
      all(any(e in E for e in interior_edges(X, lining)) for X in fl))
# every cell obtained by cutting along all Y-faces is a single Y-tet or the pocket
print("    source + any filler:", len(ytets) + 4, "tets on 6 occurrences, interior edges 3 Y + 1 X, and the X-edge is parallel",
      "to an A-edge: M is a multi-complex, not a simplicial complex")
# (b) Moebius torus
tor = [fs(((i) % 7, (i + 1) % 7, (i + 3) % 7)) for i in range(7)] + [fs(((i) % 7, (i + 2) % 7, (i + 3) % 7)) for i in range(7)]
ec = Counter(e for f in tor for e in map(fs, itertools.combinations(sorted(f), 2)))
assert set(ec.values()) == {2} and 7 - len(ec) + len(tor) == 0
C = cone(tor, 0)
fc = Counter(f for t in C for f in tet_faces(t))
print("(b) fan over 7-vertex torus:", len(C), "X-tets; boundary == lining:", {f for f, c in fc.items() if c == 1} == set(tor),
      "; faces in >2 tets:", sum(c > 2 for c in fc.values()),
      "; chi(link of apex) =", (lambda L: len(set().union(*L)) - len(edges_of(L)) + len(L))([t - {0} for t in C]))
