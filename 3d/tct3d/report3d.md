# The Triangle-Cycle Tree in 3D: what survives, what fails, and a working prototype

All statements were re-run independently where marked (✓).
Code: this directory.

## Verdict
"3D works exactly like 2D, just with tetrahedra and more overhead" is **false**.

| 2D statement | 3D | where |
|---|---|---|
| every simplex in exactly one layer; every vertex new in exactly one layer | survives (proved, any dimension) | Lemma 2 |
| depth = BFS distance; a code prefix decodes a ball | survives (proved; checked every run) | Lemma 2, Thm 1 |
| layers form a tree (pocket tree) | survives as a canonical object (proved) | Lemma 1 |
| decoder reconstructs the tree while decoding | fails in general (touching pockets) | 4.5 |
| every pocket is a ball | fails: solid torus ✓, knot exterior | 4.1, 4.2 |
| every lining is a sphere | fails: torus ✓, genus 2, pinched ✓ | 4.1-4.3 |
| a layer is a cyclic word | fails already at the root (shell dual is 3-/4-valent) | 4.4 |
| a chord splits a pocket | fails (chord edges never separate; chord triangles need not) | 4.6 |
| returns are cheap | fails: >= M(K,r) "far" steps, each an index into a 2D frontier | Lemma 7 |
| worst case linear | open; for all 3-spheres at least as hard as Gromov's question | 8 |

## Definitions
K closed simplicial 3-manifold, d(v) = graph distance from r. Layer L_k = tetrahedra with smallest vertex
distance k; level-k region R_k = tetrahedra with all distances >= k; pocket = class of R_k under triangle
adjacency; lining = triangles separating a pocket from the rest; shell = tetrahedra of the pocket in L_k.

## Proved
- Lemma 1 (tree): pockets of level k+1 lie in a unique pocket of level k.
- Lemma 2 (coverage, depth = distance): a tetrahedron has vertex distances m, m+1 only; each lies in exactly
  one shell; each vertex v != r is childside of exactly one shell, at tree depth d(v)-1.
- Lemma 3: lining triangles have all vertices at distance k; lining vertices = pocket vertices at distance k.
- Lemma 4: every shell tetrahedron is reached by completing stars of lining vertices from lining triangles.
- Lemma 5: lining is a mod-2 cycle; in S^3 it is connected (Mayer-Vietoris), possibly only through pinches.
- Theorem 1: the layered star-completion coder emits exactly L_k in round k; new vertices get their BFS
  distance; the code up to round k decodes the ball of radius k.
- Lemma 6: the root block is a 2D peeling of the 2-sphere lk(r).
- Lemma 7: far steps >= M(K,r) = sum_x (c(x)-1), c(x) = components of the lower link of x.
- Lemma 8: exclusion rules for impossible apexes (asserted).

## Conjectures
- A: stacked 3-spheres need no far steps (0 in 535,324 coded stacked tetrahedra).
- B (sketch): bits <= cN + O(F log N), F = far steps; linear whenever F = O(N / log N).

## Counterexamples
- Two solid tori, heegaard(3,3,3): 33 vertices, 162 tets. ✓ Level 3 lining: V=9 E=27 F=18, chi 0,
  closed 2-manifold, genus 1; far region b1 = 1, |Hom(pi1,S3)| = 6 (solid torus). Level 2 lining pinched.
- heegaard(4,4,8): ✓ genus-1 linings at levels 3..8.
- Trefoil exterior (661,552 tets): far region at depth >= 95 has genus-1 lining and |Hom(pi1,S3)| = 12
  (not a solid torus, so knotted; "trefoil" rests on the construction). Round-trips.

## Prototype (tct3d.py, model3.py)
One routine = encoder and decoder. Per level, per lining item, complete the star of every lining vertex;
symbols N | R i | E i | G i | A v. Real prefix bitstream + KT estimate with decoder-known contexts.
Verification: 121 complexes, 67,284 round trips, 5,538,330 tetrahedra; ✓ quick suite re-run:
51 complexes, 22,908 round trips, 1,504,764 tetrahedra, all checks passed, fallback A never used.

## Results (bits per tetrahedron; KT = estimate, prefix = real bits)
| family | n | tets | TCT prefix | TCT KT | FIFO cut-border KT | LIFO KT |
|---|---|---|---|---|---|---|
| Delaunay, coned | 10,001 | 66,373 | 3.453 | **1.874** | 2.002 | 2.590 |
| grid, coned | 8,001 | 45,486 | 3.313 | **0.506** | 0.963 | 2.036 |
| flip-mixed | 3,000 | 25,445 | 4.030 | **2.795** | 2.975 | 3.211 |
| stacked | 10,000 | 29,990 | 2.582 | 1.359 | 1.501 | **1.325** |
| suspension | 1,000 | 3,984 | 2.967 | 1.361 | **0.778** | 1.138 |

Published (different meshes, real coders): Grow&Fold 7; cut-border about 2 (1.72-2.14); TetStreamer
entropies down to 1.6; streaming compressor 3.48-3.98 (Isenburg et al. 2006).
Honest notes: a "flat" order (stars in creation order, no tree) gives identical numbers; level contexts did
not help; the baseline is our own; bits per vertex are meaningless in 3D (tets/vertex unbounded).

## Theory
Gromov's question (are 3-spheres with N tetrahedra at most C^N?) is open. LC spheres are exponentially many
(Durhuus-Jonsson; Benedetti-Ziegler, arXiv:0902.0436), but not all 3-spheres are LC. A uniquely decodable
cN-bit code for all 3-spheres would answer Gromov's question, so an unconditional 3D analogue of the 2D
11n - 24 theorem is at least as hard. Counted by vertices, growth is 2^Omega(n^2) (Nevo-Santos-Wilson,
arXiv:1408.3501): no code can be linear in vertices.

## Reproduce
python3 test3.py [quick] | bench3.py | checks3.py 2000 | torus3.py torus 3 3 3 | torus3.py torus 4 4 8 |
torus3.py knot 100 pi1 code | analysis3.py | tune3.py 1500 | measure3.py 2000 delaunay,stacked tct,fifo
