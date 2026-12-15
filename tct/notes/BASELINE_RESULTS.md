# BFS-layer baseline (Bajaj-style) vs the TCT peeling coder: results

Referee question: "Isn't TCT just BFS layering?" Short answer: no. A Bajaj-style layer coder
built from the same per-face peeling decisions, the same context search and the same mixing engine
is worse in every family. The whole gap comes from how faces whose three vertices lie in one layer
are coded. TCT finds them lazily inside its region tree; a layer scheme has to look for them on
every contour edge.

## Table (n = 10,000, bits per vertex, benchmark root)

| Family | Layer baseline, KT | Layer baseline, mixing | TCT peeling, mixing | Edgebreaker, same machinery |
|---|---|---|---|---|
| near-uniform | 3.581 | 3.505 | 3.313 | 3.357 |
| Delaunay-like | 2.522 | 2.501 | 2.430 | 2.578 |
| stacked | 2.949 | 2.825 | 2.723 | 3.038 |

- "Mixing" means `cm2` logistic mixing, APM and the product-form location predictor (`tied2`): the
  same configuration as the TCT column. The real arithmetic-coded file is 3.506 / 2.501 / 2.826
  bits per vertex and decodes back identically.
- The Edgebreaker column is `eb_cost(..., lr=True)`, which reproduces the brief's numbers.
  Without the LR input it gives 3.359 / 2.578 / 3.038.
- The baseline's contexts were chosen by `ctxsearch.py` on the tuning graphs (seed 777),
  never on the benchmark graphs. The log is in `search_layer.log` and the spec in `spec_layer.py`.

**12 random root darts** (every second run on the mirror image; the same darts for both coders):

| Family | Layer mean ± sd | TCT mean ± sd | Layer − TCT, per root (min … max) |
|---|---|---|---|
| near-uniform | 3.5018 ± 0.0058 | 3.3139 ± 0.0026 | +0.178 … +0.199 |
| Delaunay-like | 2.5054 ± 0.0033 | 2.4345 ± 0.0054 | +0.062 … +0.080 |
| stacked | 2.8335 ± 0.0049 | 2.7224 ± 0.0029 | +0.102 … +0.119 |

The gap is 12 to 70 times the spread over roots. The baseline is worse at every root.

## Where the baseline loses bits (benchmark root, bits per vertex: TCT / Layer / difference)

| Decision class | uniform | Delaunay | stacked |
|---|---|---|---|
| region-start test (TCT) / bubble flags (Layer) | 0.305 / 0.724 / +0.419 | 0.032 / 0.489 / +0.458 | 0.470 / 0.629 / +0.160 |
| T-face / bubble positions | 0.232 / 0.437 / +0.205 | 0.047 / 0.126 / +0.079 | 0.328 / 0.419 / +0.091 |
| contour offset L(d) (advance or chord) | 0.673 / 0.239 / −0.434 | 0.491 / 0.034 / −0.457 | 0.294 / 0.153 / −0.141 |
| new vertex? (N) | 1.477 / 1.475 / −0.001 | 1.701 / 1.692 / −0.009 | 1.185 / 1.176 / −0.009 |
| side (contour vs child) | 0.339 / 0.335 / −0.004 | 0.132 / 0.133 / +0.001 | 0.130 / 0.128 / −0.002 |
| return rank P(q) | 0.287 / 0.295 / +0.008 | 0.027 / 0.026 / −0.001 | 0.316 / 0.318 / +0.002 |
| **total** | 3.313 / 3.505 / **+0.192** | 2.430 / 2.501 / **+0.071** | 2.723 / 2.825 / **+0.102** |

How to read it:

- **Strip decisions cost the same.** New vertex, side and return rank agree to within
  0.01 bit per vertex. The walk order, the start points the tree hands down, and the flat contour
  list versus the region queue make no measurable difference.
- **The same-layer faces make the whole difference.** The first, second and offset rows together
  hold everything that concerns faces lying in one layer and chords between contour vertices.
  - TCT: 1.210 / 0.570 / 1.092 bits per vertex.
  - Layer baseline: 1.400 / 0.649 / 1.201 bits per vertex.
  - That accounts for the whole gap.
- **Why TCT is cheaper here.** TCT meets such a face only when the walk hits a chord. The chord cuts
  off a sibling region, and that region's start edge is tested once, so the test is asked where a
  same-layer face is likely. The layer scheme removes bubbles before the strips (Bajaj's separation
  of strips and bubbles), so it must flag every contour edge. Most of those flags are "no", and
  they cost more than the chord offsets they save.

Counts on the uniform graph: 896 contours, 398 branching vertices (on two or more contours),
2,939 bubbles (5 of them hidden behind chords), 343 chords and 1,974 returns.

## What was built

`layer_baseline.py`: one routine serves encoder and decoder, as in `lazy2`. Contexts see decoder
state only.

1. **Layer 0.** Root dart (r, v0) and the root star, exactly as in TCT.
2. **Contours of layer k.** These are the closed child-side loops sealed by the strip walks of
   layer k−1.
   - They form a flat list per layer, sorted by decoder label.
   - Each contour starts at its smallest label.
   - Nothing is inherited from the walk that sealed it: no parent, start point or direction.
3. **Bubbles of layer k** (all three vertices at distance k), coded first:
   - Each contour edge gets one flag.
   - On a hit, the third vertex is coded as an offset along the contour.
   - The contour then splits, and both parts are scanned too.
4. **Strips of layer k.** One walk per contour, one symbol per face:
   - N: new vertex.
   - L(d): advance on the contour (d = 1), or a chord (d ≥ 2).
   - P(q): return to an earlier layer-k+1 vertex.

   These are exactly the lazy2 per-face decisions. The first face of each walk is forced to N and
   costs nothing. A chord's cut-off part joins the same layer's work list, and its chord edge gets
   a bubble flag. This catches bubbles that touch the contour only at their corners.

**Choices the paper leaves open, or where the baseline departs from its text:**

- **C1, contours.** A contour is a cycle of layer-k vertices bounding one unexplored disk. Bajaj
  et al. use maximal paths of within-layer edges, split at branching points. Contours cannot be
  recomputed from the decoded faces alone: where two contours touch at a branching point, the order
  of the fans around it is not determined. That is presumably why the paper transmits the layout.
- **C2, layer layout.** The paper's Sec. 3.1 sends the number of contours, their lengths and the
  branching vertices up front. Here that layout is implied by the N and P symbols instead.
- **C3, march bits.** The paper never defines them. I read them as a choice per strip face:
  advance on the parent contour or on the child contour. Chord offsets and return ranks use TCT's
  unary location coding with contexts. The paper uses local indices of ⌈log₂ n⌉ bits, which is a
  weaker reading; mine favours the baseline.
- **C4, bubbles.** They are coded before the strips: one flag per contour edge, then an offset. The
  paper codes them inside "exceptional strips" as a start vertex, span and relative index triples
  (about 6 bits per bubble triangle).
- **C5, order.** Contours go by smallest label, and split or cut-off parts go to the front of the
  layer's work list. No fans are needed, because every face is reached.

A structural fact worth stating in the paper: the contours of the BFS layering are the same cycles
as TCT's pockets. The layering forces them. What a layer scheme lacks is not the pockets but the
tree: which region a pocket hangs in, and where its walk starts. The measurements show that this
bookkeeping is worth nothing on its own. It pays off because it places the tests for same-layer
faces in sibling regions cut off by chords.

**Tests** (`test_layer.py 10`, log in `test_layer_results.log`):

- **Exhaustive:** n = 4–10, every dart, both orientations, 28,032 rooted runs.
- **Random and nested:** 672 runs on hull, flip-mixed, stacked and nested graphs with n ≤ 300.
- **Checked in every run:**
  - The decoder rebuilds the identical graph, from recorded decisions or from real arithmetic-coded
    bytes.
  - The encoder and decoder context traces are identical.
  - Depth equals BFS distance.
  - The prefix through layer k is exactly the set of faces whose smallest vertex distance is at
    most k.
  - After the contour bubbles of layer k, the decoded vertices are exactly those at distance at
    most k.
- **Cases exercised:** branching vertices (2,952) and bubbles hidden behind chords (88).

## Paragraph for Section 7.2 (draft)

> *Is TCT just BFS layering?* Bajaj, Pascucci and Zhuang [DCC 1999; Comput. Geom. 14, 1999] already
> split a mesh by BFS distance into vertex and triangle layers. They code each triangle layer as
> strips between a parent and a child contour, and code "bubbles" (faces whose three vertices lie in
> one layer) separately with explicit positions. To isolate what the region tree adds, we
> implemented this scheme with the TCT per-face peeling symbols on the strips, the same greedy
> context search on separate tuning graphs, and the same mixing coder. Its contours are exactly
> TCT's pockets, since the layering forces them. They differ only in being kept as a flat list per
> layer, each restarted at its smallest label, without a tree. On the strips both coders spend the
> same bits to within 0.01 bit per vertex. The difference lies entirely in the faces within one
> layer. TCT meets them only when a chord cuts off a sibling region, whose start edge is tested once.
> The layer scheme must test every contour edge. That costs it 0.19, 0.07 and 0.11 bits per vertex
> on near-uniform, Delaunay-like and stacked triangulations (3.505, 2.501, 2.825 against 3.313,
> 2.430, 2.723). The spread over 12 random roots is at most 0.006, and every root is worse by at
> least 0.06. The tree therefore earns its keep, but only through where it places the same-layer
> faces; the order of the walks and their start points make no measurable difference. The layer
> scheme still beats Edgebreaker on Delaunay-like and stacked graphs, but not on near-uniform ones.

**Appendix B row:**

| Coder | uniform | Delaunay-like | stacked |
|---|---|---|---|
| BFS-layer baseline (Bajaj et al.-style), same contexts / mixing, KT \| CM | 3.581 \| 3.505 | 2.522 \| 2.501 | 2.949 \| 2.825 |

## Do Bajaj, Pascucci and Zhuang already form a coordinate system without claiming it?

**Partly.** Their scheme implicitly assigns every vertex a two-part address, but they use it only as
a numbering for compression. It lacks what makes a coordinate system relational.

What is there:

- **Depth.** Layer k is built from layer k−1 by breadth-first traversal from a randomly chosen
  seed (Def. 2.1, Sec. 2.2). So the layer number equals graph distance from the seed, although the
  paper never says so in those words.
- **Position.** Inside a layer, vertices get local indices 0 … n−1: branching vertices first, then
  each contour's vertices in order from its start (Sec. 2.3). The global index is the local index
  plus the sizes of all earlier layers (Sec. 2.4). So (layer, local index) addresses every vertex,
  and the local index mostly follows position along a contour.
- **Neighbourhood.** The progressive follow-up paper (Vis 1999) says the layering is used to
  "index and establish local neighborhood", and that it "implicitly induces the vertex numbering".

What is missing:

- **Purpose.** The address is never called a coordinate or a label. Its stated purpose is saving
  bits: a local index needs fewer bits than a global one. Their only locality claims concern
  blocking and error resilience ("every triangle layer is dependent on only two adjacent vertex
  layers"). Progressive decoding appears only as future work. There is no random access, no
  partial or ball decoding, and no update locality.
- **Not relational.** The local index is a serial number fixed by arbitrary choices: the order of
  contours in a layer, a start "at an arbitrary edge", and branching vertices numbered first. It
  says nothing about where a vertex sits relative to the previous layer.
- **No tree.** Neither paper defines how a child contour is matched to its parent contour, so
  there is no tree and no path from the seed to a vertex.
- **No proofs.** Not even layer = distance is stated, and no prefix (ball) property is claimed.

**Suggested positioning for the paper:** credit Bajaj et al. with the BFS layers and per-layer
contour indexing, i.e. the depth axis, plus a flat within-layer serial number. Present TCT's
contribution as making the second component relational (through the tree) and proving its
properties. The experiment above adds the compression side: the tree also pays for itself in bits,
through its handling of same-layer faces.

One caution for the paper: Bajaj et al. report about 3 bits per triangle (roughly 6 bits per
vertex) on graphics meshes, with static Huffman coding. Those numbers are not comparable with this
table (different meshes, different entropy coder). The baseline here is their layering scheme run
on our machinery.
