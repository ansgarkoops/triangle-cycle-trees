# tet_tree_canon.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Canonical tet-tree of a closed oriented lining L (faces CCW from outside), rooted at dart (p0, p1).
Rule (no choices left):
  * apex = p0;  D = faces of L not containing p0
  * start face  = the face across edge p1->p2, where (p0, p1, p2) is the lining face on dart p0->p1
  * BFS over D; a face entered through edge (u,v) looks at its two other edges in its own CCW order;
    the adjacency is KEPT if the neighbour is in D and not yet reached, otherwise the edge stays OPEN
  * tets = p0 + f for f in D;  each open interior edge e of D gives the doubled face p0 + e"""
import os
import itertools
from collections import deque

def canonical_tet_tree(L, p0, p1):
    third = {}
    for a, b, c in L: third[(a, b)] = c; third[(b, c)] = a; third[(c, a)] = b
    p2 = third[(p0, p1)]
    face_of = lambda u, v: (u, v, third[(u, v)])                 # face on the left of dart u->v
    start = face_of(p2, p1)                                        # across edge p1-p2, away from p0
    key = lambda f: frozenset(f)
    inD = lambda f: p0 not in f
    seen = {key(start)}; order = [start]; kept = []; open_edges = []
    dq = deque([(start, (p2, p1))])
    while dq:
        f, (u, v) = dq.popleft()
        i = f.index(u)
        rot = f[i:] + f[:i]                                        # (u, v, w)
        for a, b in ((rot[1], rot[2]), (rot[2], rot[0])):          # the two other edges, CCW
            g = face_of(b, a)
            if not inD(g): continue                                 # edge of the cone's own boundary
            if key(g) in seen:
                if frozenset((a, b)) not in {frozenset(e) for e in kept}: open_edges.append((a, b))
                continue
            seen.add(key(g)); order.append(g); kept.append((a, b)); dq.append((g, (b, a)))
    open_edges = list({frozenset(e): e for e in open_edges}.values())
    tets = [(p0,) + f for f in order]
    D = [f for f in L if inD(f)]
    assert len(order) == len(D) and len(kept) == len(tets) - 1     # connected, and a tree
    return tets, kept, open_edges

if __name__ == '__main__':
    import sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct')); import enum_tri
    oct_ = [(0,2,3),(0,3,4),(0,4,5),(0,5,2),(1,3,2),(1,4,3),(1,5,4),(1,2,5)]
    tets, kept, op = canonical_tet_tree(oct_, 0, 2)
    print('octahedron, root dart (a=0, c=2):'); print('  tets', tets); print('  doubled face(s): p0 +', op)
    runs = 0
    for n in range(4, 11):
        for faces in enum_tri.all_triangulations(n):
            for (a, b, c) in faces:
                for p0, p1 in ((a, b), (b, c), (c, a)):
                    t1 = canonical_tet_tree(faces, p0, p1); t2 = canonical_tet_tree(list(reversed(faces)), p0, p1)
                    assert t1 == t2; runs += 1                      # independent of input face order
    print('all spheres n=4..10, every root dart: tree + deterministic in', runs, 'runs')
