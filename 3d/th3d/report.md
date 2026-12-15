# Forcing a "3D MOP" in the TH tree

Scope: the MOP-construction step of one TH node T (P at distance k−1, C at distance k, deep vertices D at distance ≥ k+1). Tags: **[proved]**, **[tested]**, **[conjecture]**, **[literature]** (from memory, not re-derived). Scripts and outputs are in this folder.

## 1. Definitions (source side)

For a simplex s with all vertices in C:
- **A-simplex**: some P-vertex lies in link(s), so s is on the childside surface.
- **Y-simplex**: no P-vertex lies in link(s), so s runs through the region beyond.

This gives A-edges, A-faces, Y-edges, Y-faces and **Y-tets** (four C-vertices; the 3D terminal face). In 2D the same rule gives walk edges and chords.

- **Pocket**: a connected component W of the graph induced on D.
- **Lining** L(W): the sided faces (f, t) with f a triangle in C and t = f + w, w in W. Sided faces are glued along each edge by rotating around it through W. The result is a closed surface on **occurrences**, which resolves all pinches.
- **Cells**: cut the region beyond along *all* Y-faces. Every cell is one Y-tet or one pocket. [proved: a tet beyond the surface with no deep vertex has four C-vertices, so its four faces are A- or Y-faces.] This needs all Y-faces, not only those whose three edges are surface edges.

| Element | Sub-kind | Splits the region? |
|---|---|---|
| Y-face | wall: Y-tet\|Y-tet, Y-tet\|pocket, pocket\|pocket | yes, jointly |
| Y-face | membrane: same pocket on both sides | no |
| Y-edge | wall edge: some C-vertex in its link | no |
| Y-edge | thread: link entirely deep | no; gives the pocket a handle |
| A-face | Z-face: layer tets on both sides | – |

## 2. Proposed M(T)

Vertices are occurrences of childside vertices. Build order: A, Y, Z, descriptors, X. M(T) is a gluing of cells, not a simplicial complex (Theorem 5).

| Relation | Kind | Meaning |
|---|---|---|
| A-face, A-edge | source | childside surface |
| Y-edge | source | graph edge between childside occurrences off the surface; wall edge or thread |
| Y-face | source | triangle on childside occurrences off the surface; wall or membrane |
| Y-tet | source | tet on four childside occurrences; terminal cell |
| Z-vertex, Z-edge, Z-face | source | occurrence identity: pinch at a vertex, along an edge, or a doubled face |
| C | descriptor | recursive pocket, attached to its entry face (the lining face carrying p0) |
| CIT | descriptor | bit on a tetrahedral cell: 0 = Y-tet, 1 = pocket (separating tetrahedron) |
| CIF (new) | descriptor | bit on an empty triangle of present edges: 1 = Y-face, 0 = no face; no 2D counterpart |
| X-tet, X-face, X-edge | auxiliary | filler of a pocket lining with more than four occurrences; no meaning |
| X-twin (optional) | auxiliary | re-glued face pair of the cut-open filler; only if a real tree is wanted |

"Maximal" in 3D: every 3-cell of M(T) is a tet and no vertex is added. This does not imply a tree-shaped dual.

## 3. Theorems

**Theorem 1 (count) [proved].** A triangulated 3-ball with all n vertices on the boundary and e interior edges has t = n − 3 + e tets and n − 4 + 2e interior faces; its dual graph has cycle rank e.

*Proof.* The boundary has 3n−6 edges and 2n−4 faces. From 4t = (2n−4) + 2f_int and Euler's n − (3n−6+e) + (2n−4+f_int) − t = 1 we get f_int = t + e − 1 and t = n − 3 + e. Cycle rank = f_int − t + 1 = e. ∎

Corollary: tetrahedron tree ⇔ e = 0. This is the 3D form of "a MOP has n−3 chords".

**Theorem 2 (obstruction) [proved].** A lining bounds a tetrahedron tree iff it is a stacked sphere (reducible to K4 by deleting degree-3 vertices). The octahedron is the smallest lining that is not. Extra vertices do not help: a tetrahedron tree has none inside and its boundary is the lining.

*Proof.* A leaf tet has three free faces, so its apex has boundary degree 3; remove it and induct. Conversely, stack in reverse order. The 4- and 5-vertex spheres are stacked; the octahedron is 4-regular. ∎

**Theorem 3 (fan) [proved].** Let L be a closed triangulated pseudo-surface on occurrences and v a vertex. Fan(L, v) = { v + f : f in L, v not in f } has |L| − deg(v) tets, no new vertex, every triangle in at most two tets, boundary exactly L, and n − 1 − deg(v) X-edges. It is a 3-ball iff L is a 2-sphere.

*Proof.* A triangle f not at v lies in one tet. A triangle v + xy lies in one tet if vxy is a face of L, otherwise two. So the boundary is (L minus star v) plus star v = L. For a sphere, L minus star(v) is a disc, and a cone over a disc is a ball. ∎

Schönhardt-type examples obstruct straight-line geometry only; the TH tree is combinatorial.

**Theorem 4 (fan cut) [proved; tested n ≤ 11].** In Fan(L, v) with L a sphere, let D = L minus star(v). Join every interior vertex u of D to the boundary of D by a BFS forest and cut the faces (v, u, parent(u)). The result is a tetrahedron tree, with exactly one cut face per X-edge (v, u).

*Proof.* Cutting D along the forest gives a disc with all vertices on its boundary, whose dual is a tree; tets of the fan correspond to triangles of D. ∎

**Theorem 5 (X parallel to source) [exhaustive search on one example].** Take an octahedral childside surface, its three diagonals as Y-edges, and one deep vertex (11 tets). The cells are three Y-tets and one pocket whose lining is again an octahedron; its three non-edges are A-edges of the surface. No vertex-free simplicial ball on the six vertices contains all three diagonals. All 9 fillers of the pocket lining use an X-edge parallel to an A-edge. Within one disk this cannot happen in 2D.

## 4. Computations

**All triangulated spheres, n ≤ 11** (`exp1_spheres.py`, `exp6_recipes.py`). "Min X-edges" is the least number of interior edges over shellable vertex-free balls. It equals the least number of flips reducing the sphere to K4 by flips and degree-3 deletions, each flip creating a never-seen edge.

| n | spheres | stacked | min X-edges 0 / 1 / 2 / 3 / 4 | fan (max-degree apex) optimal | split+fan optimal |
|---|---|---|---|---|---|
| 6 | 2 | 1 | 1 / 1 | 2 | 2 |
| 7 | 5 | 3 | 3 / 2 | 5 | 5 |
| 8 | 14 | 7 | 7 / 6 / 1 | 10 | 14 |
| 9 | 50 | 24 | 24 / 20 / 5 / 1 | 30 | 50 |
| 10 | 233 | 93 | 93 / 97 / 34 / 8 / 1 | 96 | 232 |
| 11 | 1249 | 434 | 434 / 502 / 242 / 63 / 8 | 346 | 1242 |

- **Split+fan** cuts the lining along all separating triangles (auxiliary X-faces), then fans each 4-connected piece from a maximum-degree vertex. It is never off by more than one X-edge.
- **Cross-check.** For n ≤ 8 the flip minimum agrees with full enumeration of fillings (1, 2, 16, 270, 11,981 for n = 4..8). Every filling has t = n−3+e.
- **Fans.** Every fan from every vertex of every sphere with n ≤ 8 is a valid manifold filling (`exp1_spheres.py`). The canonical fan cut gives a tree for every vertex of every sphere with n ≤ 11 (`exp3_cut.py`).
- **Tree cuts.** All 286 fillings with n ≤ 7 admit a tree cut with one face per interior edge. For general balls this is a conjecture.
- **Large n [literature].** Sleator, Tarjan and Thurston showed some n-vertex spheres need 2n − 10 tets, i.e. about n X-edges, so X is not a bounded overhead per pocket.

**Non-ball filling (`exp7_nonball.py`).** Among the 11,981 locally valid fillings at n = 8, exactly one has no shelling. It has 15 tets, all 28 edges of K8, and is non-orientable, so it is not a ball. Coned off it is a 9-vertex non-orientable closed 3-manifold, presumably Walkup's twisted S²-bundle [literature]. Local link conditions therefore do not characterise valid fillers.

**Y-edges in vertex-free fillings (`exp2_yedges.py`).** For every sphere with n ≤ 7 and every set R of non-edges, tested whether a vertex-free ball contains R. It fails for the octahedron with all three diagonals and for one 7-vertex sphere (5 minimal bad sets of 4 edges). The octahedron case does occur in a real triangulation with one interior vertex.

**Random 3-spheres (`exp4_random.py`).** Delaunay of N random points in a ball plus a vertex at infinity, random root, global distance layers:

| | N=300, 20 complexes | N=1500, 3 complexes |
|---|---|---|
| Y-edges / of which threads | 4863 / 21 | 3906 / 10 |
| Y-faces with 0 / 1 / 2 / 3 Y-edges | 387 / 6106 / 3895 / 812 | 250 / 4964 / 2993 / 579 |
| membranes | 188 | 135 |
| Y-tets | 6388 | 4893 |
| Z-faces | 627 | 431 |
| pockets | 86 | 27 |
| lining is one sphere | 84 | 25 |
| … with no repeated occurrence | 34 | 13 |
| lining of genus 1 | 2 | 2 |
| pockets with b1 > 0 | 14 | 7 |
| … of which the lining is a sphere | 12 | 5 |

Y-faces whose three edges are all surface edges (the separating-triangle kind) are about 3% of Y-faces. Most linings are spheres but pinched. At levels ≥ 3 about a third of the pockets are not balls.

**Pillar example (`exp4_random.py pillar`).** Two close poles a, b, an outer equator and an inner ring. Edge ab is a thread whose link is the inner ring; the lining is an unpinched sphere, yet the pocket has b1 = 1 (a solid torus).

## 5. What "maximal" can mean

| Option | Always exists? | Dual | Verdict |
|---|---|---|---|
| (a) tetrahedron tree on the given occurrences | no (octahedron) | tree | impossible in general |
| (b) vertex-free filling (fan or split+fan) | yes, any lining | cycle rank = number of X-edges | recommended |
| (c) tetrahedron tree after cutting e faces, plus e X-twins | yes for the fan; tested n ≤ 7 otherwise | tree | only if the tree is needed |
| (d) X-vertex (cone from a new centre) | yes | a cycle at every lining vertex | worse than (b) |

Shellable or constructible balls are not a useful middle notion: the fan is already shellable, and shellability does not give a tree.

## 6. What X must never change

1. **Pocket identity.** Pockets are the components of deep vertices, fixed before any X exists. An X-face never splits or merges pockets.
2. **Linings.** Sided faces and occurrences stay as they are. X adds no occurrence in option (b); in option (c) the extra occurrences are X-twins, never confused with Z.
3. **Children.** Child count, child order, and each pocket's p0 (in 3D a flag: vertex, edge, face on the lining).
4. **C/CIT/CIF assignment.** X-tets carry no CIT bit and X-faces no CIF bit.
5. **Source identity.** An X-element with the same vertices as an A- or Y-element stays a separate element.

The fan with apex p0 meets all five because it is a function of (lining, p0) only.

## 7. Still missing

1. **Tets as relations.** Y-tets (source) and X-tets (auxiliary); CIT lives on tetrahedral cells.
2. **Face-existence bit (CIF).** An empty triangle of present edges may be a wall, the meridian disc of a handle, or no face.
3. **Threads and membranes.** They bound no cell and cannot always sit in a vertex-free M. They are best handed to the child, like the lazy-Y chords of `lazy.py`. In the child layer a thread is a P-edge off the lining with a ring of 2-2 tets; a membrane is a P-triangle with 3-1 tets on both sides. The shell count #3-1 = 2nP−4 changes accordingly.
4. **Genus.** The child's childside surface need not consist of spheres. The fan still fills a genus-g lining but the result is not a ball. A knotted thread gives a region that no set of faces cuts into balls.
5. **Pinch types.** Besides Z-vertex and Z-edge there is the Z-face, and a pinch where the layer touches itself at a vertex while the region beyond stays connected. Sided-face gluing handles all of them, but they need names and tests.
6. **Not proved.** One-face-per-interior-edge tree cuts for arbitrary vertex-free balls; a bound on how far split+fan is from optimal; whether every orientable genus-g lining bounds a vertex-free handlebody.

## 8. Recommendation

1. Define M(T) per cell: the source complex (A, Y including Y-tets, Z) plus one filler per pocket.
2. Use split+fan with apex p0 as the filler: X-faces on the lining's separating triangles, then the fan in each piece. Stacked linings get their tetrahedron tree with zero X-edges; the octahedron gets one.
3. Do not require a tree; state Theorem 1 instead. If an encoding order needs a tree, use the canonical fan cut and record nothing.
4. Treat wall Y-faces eagerly and threads/membranes lazily in the child.
5. Before porting further, test the one-layer shell with threads and membranes on the parentside and a genus-1 childside.

## 9. Files

| File | Content |
|---|---|
| `balls.py` | filling enumerator, manifold check, shelling, fan, stackedness, min flips |
| `exp1_spheres.py` / `exp1.out` | stacked, min X-edges, all fillings |
| `exp2_yedges.py` / `exp2.out` | prescribed Y-edge sets |
| `exp3_cut.py` / `exp3.out` | tree cuts and the fan cut |
| `exp4_random.py` / `exp4_300.out`, `exp4_1500.out`, `exp4_pillar.out` | random-layer statistics and the pillar |
| `exp5_examples.py` / `exp5.out` | octahedron with three Y-diagonals; fan over the 7-vertex torus |
| `exp6_recipes.py` / `exp6.out` | fan and split+fan against the optimum |
| `exp7_nonball.py` / `exp7.out` | the non-orientable n = 8 filling |
