# tet_tree.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Any closed triangulated lining L (sphere, torus, ...) -> tet-tree, no new vertices.
1. pick apex v (p0); D = faces of L not containing v
2. glue D's triangles only along a spanning tree of D's dual graph -> a polygon triangulation (a MOP on occurrences)
3. cone the MOP from v -> tets v+f, glued along v+e for tree edges e -> dual graph is a tree (tet-tree)
Check: tet dual is a tree; re-identifying the cut faces gives back boundary exactly L."""
import os
import itertools, random
from collections import defaultdict, deque, Counter

def tet_tree(L, v):
    D = [f for f in L if v not in f]
    byedge = defaultdict(list)
    for i, f in enumerate(D):
        for e in itertools.combinations(sorted(f), 2): byedge[e].append(i)
    seen = {0}; tree = []; dq = deque([0])
    while dq:
        i = dq.popleft()
        for e in itertools.combinations(sorted(D[i]), 2):
            for j in byedge[e]:
                if j not in seen: seen.add(j); tree.append((i, j, e)); dq.append(j)
    assert len(seen) == len(D)
    tets = [tuple(sorted((v,) + f)) for f in D]
    # interior faces of the tet-tree = cone over tree edges; cut (X-twin) faces = other interior edges of D
    interior = {e for e, fs in byedge.items() if len(fs) == 2}
    cut = interior - {e for _, _, e in tree}
    # tet dual graph is a tree: |tets|-1 glued faces, connected
    assert len(tree) == len(tets) - 1
    # boundary check: faces in exactly one tet, plus the cut faces counted twice (two occurrences each)
    fc = Counter(f for t in tets for f in itertools.combinations(t, 3))
    bd = Counter({f: 1 for f, k in fc.items() if k == 1})
    for e in cut: bd[tuple(sorted((v,) + e))] += 2          # opened faces: two boundary occurrences
    glued_back = {f for f, k in bd.items() if k in (1,)}   # after re-identifying twin pairs, these remain
    assert glued_back == {tuple(sorted(f)) for f in L}, "boundary is not L"
    return len(tets), len(cut)

def torus7():   # Moebius' 7-vertex torus
    return [tuple(sorted(((i)%7, (i+1)%7, (i+3)%7))) for i in range(7)] + \
           [tuple(sorted(((i)%7, (i+2)%7, (i+3)%7))) for i in range(7)]

def octahedron():
    return [(0,2,3),(0,3,4),(0,4,5),(0,2,5),(1,2,3),(1,3,4),(1,4,5),(1,2,5)]

if __name__ == '__main__':
    import sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
    print('octahedron', [tet_tree(octahedron(), v) for v in range(6)])
    print('torus7   ', [tet_tree(torus7(), v) for v in range(7)])
    from enum_tri import *  # noqa
    import enum_tri
    n_ok = 0
    for n in range(4, 11):
        for faces in enum_tri.all_triangulations(n):
            for v in {x for f in faces for x in f}:
                tet_tree([tuple(sorted(f)) for f in faces], v); n_ok += 1
    print('sphere checks', n_ok)
