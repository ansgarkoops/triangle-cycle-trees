# The TCT region tree is the split tree of the distance function

This proves that the region tree of the TCT peeling coder (`lazy2`) is the split tree of the
graph-distance function from the root, sampled at every level. That split tree is also the contour
tree and the Reeb graph of the distance function. The proof is combinatorial.
`split_tree_check.py` verifies the full statement on the implementation:
- exhaustively for n = 4–10, every dart, both orientations (28,032 rooted runs);
- on 60 random graphs;
- on the three n = 10,000 benchmark graphs.

The log is in `split_tree_check_results.log`.

## Setting

- **G** is a triangulation of the sphere S² with n ≥ 4 vertices. **r** is the root, and **d(v)** is
  the BFS distance from r.
- Adjacent vertices have |d(u) − d(v)| ≤ 1. So every face has distance pattern (k,k,k), (k,k,k+1)
  or (k,k+1,k+1).
- **V>j** = {v : d(v) > j}. **𝒞_j** is the set of connected components of the induced subgraph
  G[V>j].
- **Level tree 𝒯.**
  - Nodes are the pairs (j, K) with K ∈ 𝒞_j, for j = 0, 1, …
  - The parent of (j+1, K′) is the unique (j, K) with K′ ⊆ K. It is unique because V>j+1 ⊆ V>j and
    K′ is connected.
  - The root is (0, V∖{r}). G − r is connected because a triangulation with n ≥ 4 is 3-connected.
- **f : S² → ℝ** is the piecewise-linear interpolation of d over the faces.

## 1. The level tree is the split tree of f

**Proposition 1.** For every j and every t ∈ [j, j+1), the components of the open superlevel set
{f > t} correspond one-to-one to 𝒞_j: each K ∈ 𝒞_j lies in exactly one component, and each component
contains exactly one K. These correspondences respect inclusion between levels. The same holds for
the closed sets {f ≥ t} with t ∈ (j, j+1]. Hence 𝒯 is the split tree of f sampled at every level.
Suppressing the nodes with exactly one child gives the split tree in the usual sense.

*Proof.*
1. **Each face contributes a connected piece with a high vertex.** Let σ be a closed face. Since f is
   linear on σ, the set σ ∩ {f > t} is convex. If it is non-empty, it contains a vertex of σ with
   d > t, i.e. a vertex of V>j. So every component of {f > t} contains a vertex of V>j.
2. **Each K lies in one component.** If u, v ∈ V>j are adjacent, the whole edge uv has f ≥ j+1 > t.
3. **Each component contains only one K.** Let u, v ∈ V>j lie in one component of {f > t}. Join them
   by a polygonal path in {f > t}. It meets finitely many faces σ₁, …, σ_m in turn.
   - Consecutive faces meet at a point y of the path, lying on a shared edge or vertex, with
     f(y) > t. That shared cell has an endpoint with d > t, because f is linear on edges and vertex
     values are integers. So consecutive faces share a vertex of V>j.
   - The vertices of V>j in one face are pairwise adjacent.
   - Hence u and v are connected in G[V>j].
4. **The closed case** is identical: a point with f ≥ t > j on an edge forces an endpoint with
   d ≥ j+1. ∎

**Remark (contour tree, Reeb graph).**
- The sublevel sets {f ≤ t} are connected. A point with f ≤ t is joined inside its face to a
  vertex u with d(u) ≤ t, and a shortest path from u to r stays at values ≤ d(u).
- So the join tree of f is a chain, and the contour tree equals the split tree (Carr, Snoeyink and
  Axen, 2003).
- On the simply connected S², the contour tree is the Reeb graph of f.

## 2. What is used about TCT (`lazy2`)

**Queue entries.** Each queue entry X has a lining P_X, whose vertices lie at level j = dep − 1.

**Facts taken from TCT's correctness argument (all asserted by the code):**
- **F1 (depth = distance).** Every vertex created while processing an entry of level j has
  distance j+1.
- **F2 (disks).**
  - P_X is a simple cycle. It bounds a closed disk D_X, namely the not-yet-emitted side.
  - The faces of D_X are partitioned into three groups: the faces emitted by X; the disks D_S of the
    siblings S cut off in X; and the disks D_Y of the loops Y sealed in X.
  - The top-level entries of one level have interior-disjoint disks.
- **F3 (symbols).** These are read directly off `lazy2`:
  - A T-entry emits one face, (P₀, P₁, P_m), and cuts off at most two siblings.
  - An I-entry emits F₀ = (P₀, P₁, c₀) and faces (p, c, x), where p ∈ P_X and c is a vertex created
    in X.
  - An L(d) face with d ≥ 2 cuts off the polygon P[i..i+d] as a sibling. The boundary of that
    sibling contains the chord p P[i+d].
- **F4 (prefix).** The faces emitted by entries of level < j are exactly the faces with smallest
  vertex distance < j.

**Definitions on the TCT side.**
- For an I-entry X, let **F_X** = D_X minus the interiors of its siblings' disks. This is a closed
  disk: D_X is cut along chords.
- Let **Int(X)** be the set of vertices in the interior of F_X. By F2, these are exactly the vertices
  created in X and in its descendants below.
- **Region tree.**
  - The nodes are the root star (level 0, Int = V∖{r}) and all I-entries.
  - The parent of a sealed loop is the entry that sealed it.
  - The parent of a sibling is the parent of the entry that cut it. T-entries are transparent: their
    pieces inherit the T-entry's parent.

## 3. Two lemmas

**Lemma 2.** Let F be a triangulated closed disk whose boundary is a simple cycle with no chord, and
suppose F has an interior vertex. Then the interior vertices of F induce a connected subgraph.

*Proof.*
1. **Every face has an interior vertex.** A face with three boundary vertices has three edges that
   are boundary edges, since there are no chords. Then F would be that single face, with no interior
   vertex.
2. **The faces of F are connected across interior edges.** The interior of F minus its finitely many
   vertices is connected, and a path in it crosses from face to face through edges.
3. **Each interior edge has an interior endpoint.** An edge with both ends on the boundary is a
   boundary edge or a chord. A boundary edge lies in only one face of F.
4. So faces adjacent across an interior edge share an interior vertex, and the interior vertices of
   one face are adjacent. ∎

**Lemma 3.** For an I-entry X, the disk F_X has no chord.

*Proof.*
1. Suppose e = ab is a chord of F_X. Its endpoints lie on ∂F_X, so they are lining vertices of level
   j. Both faces of G containing e lie in F_X.
2. **Both faces are emitted by X itself.** The faces of a sealed child's disk D_Y have all vertices
   at distance ≥ j+1, by F1 and F2.
3. **So each face is an L-face (p, c, P[i+d]) with {p, P[i+d]} = {a, b}.** By F3, F₀ contains the
   lining edge P₀P₁, which is not a chord.
4. **If d = 1,** then e is the lining edge p P[i+1], which the walk passes. It lies on ∂F_X: a
   contradiction.
5. **If d ≥ 2,** then the polygon P[i..i+d] is cut off as a sibling whose boundary contains e. So e
   lies on ∂F_X: again a contradiction. ∎

## 4. The theorem

**Theorem.** For every level j, the map X ↦ Int(X) is a bijection from the level-j nodes of the TCT
region tree onto 𝒞_j. It maps the parent relation of the region tree onto that of 𝒯. Hence the TCT
region tree is isomorphic to the level tree 𝒯, i.e. to the split tree of the distance function
(Proposition 1).

*Proof.* Fix a level-j I-entry X. The root star is the case j = 0.
1. **Int(X) ⊆ V>j.** Its vertices are created in X or later, so d ≥ j+1 by F1.
2. **Int(X) is a union of components of G[V>j].** Every neighbour of an interior vertex of F_X lies
   in F_X. Such a neighbour is either interior, or on ∂F_X, where d = j.
3. **Int(X) is exactly one component.**
   - F_X has no chord (Lemma 3).
   - It has an interior vertex: c₀, created by the start symbol I.
   - So Int(X) is connected (Lemma 2), and by step 2 it is a single component.
4. **Every v ∈ V>j lies in Int(X) for exactly one X.**
   - All neighbours of v have d ≥ j, so every face around v has smallest distance ≥ j.
   - By F4 and F2, each face around v lies in F_X for some level-j I-entry X. T-faces have all
     three vertices at level j, so they do not contain v.
   - Vertex v is on no boundary ∂F_X, because those vertices have d = j. So no edge vw is a boundary
     edge, and both faces on vw lie in the same F_X.
   - Going around v, all faces at v lie in one F_X, so v ∈ Int(X).
   - Uniqueness follows from interior-disjointness.

   With step 3, the map is therefore onto 𝒞_j and injective.
5. **Parents correspond.**
   - If Y is sealed in X, then D_Y ⊆ F_X and so Int(Y) ⊆ Int(X).
   - If Y is a sibling cut in Z, then F_Y ⊆ D_Z, and its parent is Z's parent. By recursion,
     Int(Y) ⊆ Int(parent(Y)).
   - Parents are one level lower. The 𝒯-parent of Int(Y) is the unique component of 𝒞_j that
     contains it, so it equals Int(parent(Y)). ∎

## 5. Consequences

- **The node set and the parent relation are fixed by G and r alone.** They do not depend on the
  root dart v₀, on start points, on walk direction, or on the order of siblings and children. Those
  conventions affect only the order in which the coder visits the tree, which is what TCT spends
  bits on.
- **Leaves are the maxima of the distance function.** These are the plateaus of the farthest
  vertices in each pocket.
- **T-regions are flat triangles**, with all three vertices at one level. They correspond to no node,
  just as a flat triangle at a single level never forms a separate superlevel component.
- **Most nodes have one child.** The benchmark graphs have 988, 91 and 1,831 tree nodes, of which
  102, 20 and 211 are split nodes. The split tree in the usual sense contracts the one-child chains.
- **Scope.** The proof covers `lazy2`, the peeling coder used for the paper's numbers. The eager
  variant (`tct.py`, which dissects sealed loops into cells) would need its own check.
