# Valence-coder baseline (Touma–Gotsman / Alliez–Desbrun) vs the TCT peeling coder: results

Referee question: "How does TCT compare with valence (degree) coding, the strongest family on
real meshes?" Short answer: **it depends on the family.** With the same per-decision contexts
search, the same mixing engine and the same graphs and roots:
- an adaptive-conquest valence coder beats TCT on Delaunay-like graphs by a small but consistent
  0.02 bits per vertex;
- TCT beats it clearly on near-uniform graphs (0.17) and stacked graphs (0.24).

The classic Touma–Gotsman conquest loses everywhere, because it needs far more splits.

## Table (n = 10,000, bits per vertex, benchmark root)

| Family | TG, KT | TG, mixing | AD, KT | AD, mixing | AD bytes | H0(valence) | TCT peeling, mixing | Edgebreaker +LR | splits TG / AD |
|---|---|---|---|---|---|---|---|---|---|
| near-uniform | 4.165 | 4.055 | 3.498 | 3.475 | 3.476 | 3.234 | **3.313** | 3.357 | 2156 / 288 |
| Delaunay-like | 2.665 | 2.624 | 2.436 | **2.416** | 2.418 | 2.430 | 2.430 | 2.579 | 1110 / 9 |
| stacked | 4.024 | 3.871 | 3.004 | 2.961 | 2.962 | 2.968 | **2.723** | 3.039 | 3023 / 278 |

- **TG** is Touma–Gotsman conquest: when the focus is full, the next focus is the next vertex along
  the old boundary.
- **AD** is Alliez–Desbrun-style adaptive conquest: the next focus is the loop vertex with the fewest
  free edges. This is the strong valence baseline.
- **Mixing** means `cm2` logistic mixing plus APM, the same engine as the TCT column. The TCT column
  also has the product-form location predictor (`tied2`). The valence coder has no counterpart to it
  for split positions, but splits cost AD at most 0.10 bit per vertex.
- **"AD bytes"** is the real arithmetic-coded file. It decodes back identically.
- **H0(valence)** is the order-0 entropy of the valence sequence, for reference only. It is the cost
  of the valences alone under a known static distribution, with no split information.

**12 random root darts** (every second run on the mirror image; the same darts for both coders):

| Family | AD mean ± sd | TCT mean ± sd | AD − TCT, per root (min … max) |
|---|---|---|---|
| near-uniform | 3.4818 ± 0.0046 | 3.3139 ± 0.0026 | +0.159 … +0.178 |
| Delaunay-like | 2.4170 ± 0.0052 | 2.4345 ± 0.0054 | −0.032 … −0.007 |
| stacked | 2.9589 ± 0.0051 | 2.7224 ± 0.0029 | +0.228 … +0.246 |

Every root goes the same way in every family. On Delaunay-like graphs, AD is better at all 12 roots,
but the margin is only about 3 times the spread over roots.

## Where the AD coder spends its bits (bits per vertex, benchmark root)

| Decision class | uniform | Delaunay | stacked |
|---|---|---|---|
| valences (v6?, v>6?, vu) | 3.148 | 2.398 | 2.651 |
| ADD vs other (add?) | 0.226 | 0.014 | 0.243 |
| split position (spl) | 0.096 | 0.004 | 0.062 |
| P / S2 flags | 0.005 | 0.000 | 0.006 |

How to read it:

- **On Delaunay-like graphs, the valence coder pays almost only for valences** (2.398 of 2.416). It
  makes 9 splits in 10,000 vertices. Its contexts take it below the order-0 valence entropy. This is
  the regime valence coding was designed for, and it edges out TCT there.
- **On near-uniform graphs, the valences alone cost more than TCT's whole code.** That is 3.148
  against 3.313 in total, and that is with contexts; the order-0 valence entropy, 3.234, is
  essentially the Tutte bound of 3.245. A valence coder therefore cannot get much below about 3.2,
  and the split overhead (0.32) comes on top of that. TCT does not code valences, so it does not
  carry this floor.
- **Stacked graphs show the same effect, more strongly.** Their skewed valence distribution
  (many valence-3 vertices, a few hubs) is cheap at order 0 (2.968). But conquest still needs 278
  splits and about 0.31 bit per vertex of split bookkeeping, and TCT's layer structure follows
  stacking far better.
- **The focus rule matters a great deal.** The same symbols with TG's fixed spiral need 7–120 times
  more splits, and that costs 0.2–0.9 bit per vertex more. Any paper comparison should use the
  adaptive rule.

## What was built

`valence_baseline.py`. One routine serves both encoder and decoder, as in `lazy2`. Contexts see
decoder state only.

1. **Root face.** The face (r, v0, w) of the root dart. Its three valences are coded first.
2. **Active loop.** L[0] is the focus f, L[1] = s, L[-1] = p. The next face is always the one on
   (f, s). Its third vertex x is decided as follows:
   - **forced x = p** when f has no free edge left (free = valence − decoded edges);
   - **forced x = s2** when s has no free edge left;
   - **otherwise one coded symbol:**
     - ADD(d): a new vertex of valence d;
     - P or S2: x = p or x = s2, which is possible only if that vertex lies on another stacked loop;
     - SPLIT(j): unary over the loop vertices that still have at least 2 free edges.
3. **No MERGE.** On the sphere, every vertex reachable from the current region lies on its own loop.
4. **Binarisation and contexts.**
   - The valence is coded as `v6?` (d = 6?), then `v>6?`, then unary away from 6 (`vu`, stopping at 3).
   - Features: free and full valence of f, s, p and s2; loop length; the last two valences; stack
     depth; steps since the last split; split-candidate count; position; and loop multiplicity.
   - Contexts were chosen by `ctxsearch.py` on the tuning graphs (seed 777), never on the benchmark
     graphs (`search_valence.py`). The logs are in `search_valence_{tg,ad}.log`.
   - The `spl` search for TG was stopped by hand after 5 contexts, because each further step took
     more than 15 minutes. Splits matter little for AD, which is the baseline that counts.

**Departures from the papers:**

- **Entropy coding.** TG used an order-2 adaptive arithmetic coder on valences. AD used its own
  free-valence contexts. Here both use the same greedy context search and mixing as TCT. That
  probably favours the baselines.
- **Closing faces.** These are implied by free counts, as in TG. AD's retriangulation step for
  irregular vertices (it targets progressive coding) is not used.
- **Focus tie-breaking.** AD breaks ties to the nearest vertex after the old focus. AD's paper
  describes more elaborate gate selection.

**Tests** (`test_valence.py 10`, log in `test_valence_results.log`):

- **Exhaustive:** n = 4–10, every dart, both orientations, three focus rules (tg, tgs, ad):
  84,096 rooted runs.
- **Random:** 120 runs on hull, flip-mixed, stacked and nested graphs with n ≤ 400. Every fourth
  graph was also decoded from real arithmetic-coded bytes.
- **Checked in every run:**
  - the face count is 2n − 4;
  - the decoder rebuilds the identical graph;
  - the encoder and decoder context traces are identical.
- **Cases exercised:** 50,223 splits and 2,756 unforced P/S2 cases.

## Paragraph for Section 7.2 (draft)

> *Valence coding.* Degree-based coders [Touma–Gotsman 1998; Alliez–Desbrun 2001] are the strongest
> family on regular meshes. We implemented both conquest rules on the same machinery. The symbols
> are ADD(valence), P/S2 and SPLIT(offset), with closing faces implied by free-edge counts. They use
> the same greedy context search on separate tuning graphs and the same mixing coder. With adaptive
> conquest, the valence coder beats TCT on Delaunay-like triangulations: 2.416 against 2.430 bits
> per vertex, consistent over 12 roots, mean difference 0.018. There it pays almost only for
> valences and needs 9 splits in 10,000 vertices. On near-uniform and stacked triangulations TCT is
> better, by 0.17 and 0.24 bits per vertex (3.313 against 3.475; 2.723 against 2.961). On
> near-uniform graphs the valence sequence alone costs 3.15 bits per vertex even with contexts. Its
> order-0 entropy of 3.23 is essentially the Tutte bound of 3.245, so a valence coder pays roughly
> the full entropy before any split information. TCT avoids this because it does not transmit
> degrees. Touma–Gotsman's fixed spiral needs 7–120 times more splits than adaptive conquest and
> loses in every family.

**Appendix B rows:**

| Coder | uniform | Delaunay-like | stacked |
|---|---|---|---|
| Valence, Touma–Gotsman conquest, same contexts / mixing, KT \| CM | 4.165 \| 4.055 | 2.665 \| 2.624 | 4.024 \| 3.871 |
| Valence, adaptive (Alliez–Desbrun) conquest, KT \| CM | 3.498 \| 3.475 | 2.436 \| 2.416 | 3.004 \| 2.961 |
