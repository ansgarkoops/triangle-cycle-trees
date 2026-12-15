<!-- README.md  version 2.0  (2026-12-13: four new figures (discovery key, ball prefix, coder example, routing); figure table renumbered) -->
# Triangle-Cycle Trees: code, tests and data

This repository holds the code, test logs and data behind the paper
**"Triangle-Cycle Trees: a relational coordinate system for planar triangulations"** (arXiv: \[to be added\]).

A Triangle-Cycle Tree (TCT) cuts a rooted planar triangulation into rings of triangles (Triangle-cycles, TCs),
ordered in a tree whose depth is the distance from the root. The code here builds the tree, encodes and decodes
triangulations with it, compares it with other connectivity coders, and runs every experiment reported in the paper.

## Requirements

- Python 3 (tested with 3.13), with numpy, scipy, networkx and matplotlib, and scikit-image for the mesh benchmark (`pip install -r requirements.txt`).
- For the exhaustive suites: **plantri 5.8** by Brinkmann and McKay, from
  <https://users.cecs.anu.edu.au/~bdm/plantri/>. It is not included here; compile it and put `plantri` on your PATH
  (or set `PLANTRI=/path/to/plantri` for `tct/run_suite_newrule.sh`).
- For the figures: `rsvg-convert` (librsvg) turns the SVG files into PNG.

Every script runs from its own folder (`cd tct; python3 test_all.py 10`). Most take their sizes as command-line
arguments and print a short usage note at the top of the file. Large inputs (n = 10,000 and more) take minutes to
hours in pure Python.

## Layout

| Folder | What is in it |
| --- | --- |
| `tct/` | The TCT encoder and decoder, the eager, lazy-Y and peeling coders, the comparison coders (Edgebreaker, valence, BFS layers), the worst-case searches and all test suites, with their logs |
| `experiments/` | Studies reported in the paper: split tree, ball prefixes, re-rooting, exactly uniform triangulations, closed test meshes, distances and routing |
| `3d/` | The outlook to three dimensions (Appendix D) |
| `figures/` | The scripts that draw the paper's figures, with the resulting images |

## Where each result comes from

Section, appendix and figure numbers refer to the arXiv version of the paper.

| Paper | Script(s) | Notes |
| --- | --- | --- |
| Sections 4–5, 7 (construction, coverage, depth = distance, lossless decoding) | `tct/tct.py`, `tct/test_all.py` | `python3 test_all.py 12`: every triangulation up to 12 vertices from every root, random families, general planar graphs |
| Theorem 8, Appendix B.1 (split tree) | `experiments/split_tree/eager_split_check.py`, `split_tree_check.py` | logs in the same folder |
| Section 6, Appendix C.6 (ball prefixes) | `experiments/ball_prefix/ball_prefix.py` | `python3 ball_prefix.py 10000 6` |
| Lemma 9, Appendix C.7 (re-rooting) | `tct/locality.py`, `tct/reroot_window.py`, `experiments/reroot/reroot_pairs.py` | logs `locality_newrule.log`, `reroot_window_newrule.log` |
| Edit locality and neighbour queries (not in the paper) | `tct/updates.py`, `tct/updates_eb.py`, `tct/query_cost.py` | logs `*_newrule.log` |
| Theorem 11, Appendix B.4 (running time) | `tct/timing.py` | |
| Appendix C.1 (eager coder) | `tct/measure4.py` | `python3 measure4.py 10000` |
| Appendix C.2 (lazy Y) | `tct/lazy.py`, `tct/test_lazy.py`, `tct/measure_lazy.py` | |
| Section 8.1, Appendix C.3 (peeling coder) | `tct/lazy2.py`, `model2.py`, `cm2.py`, `tied2.py`; Edgebreaker `tct/eb2.py`; table `tct/compare2.py` | `compare2_newrule.log` |
| Appendix C.3 (exactly uniform triangulations) | `experiments/uniform/ps_sampler.py` (Poulalhon–Schaeffer sampler), `run_coder.py` | results in `coder_runs.jsonl` |
| Section 8.1, Appendix C.11 (closed test meshes) | `experiments/meshes/meshes.py`, `mesh_bench.py` | `python3 mesh_bench.py 6`; log `mesh_bench.log`; needs scikit-image |
| Appendix C.4 (BFS-layer baseline) | `tct/layer_baseline.py`, `spec_layer.py`, `test_layer.py`, `layer_compare.py`, `search_layer.py` | logs `layer_compare_newrule.log`, `search_layer.log`; summary `tct/notes/BASELINE_RESULTS.md` |
| Appendix C.5 (valence baseline) | `tct/valence_baseline.py`, `spec_valence.py`, `spec_valence_ad.py`, `test_valence.py`, `valence_compare.py`, `search_valence.py` | summary `tct/notes/VALENCE_RESULTS.md` |
| Theorem 12, Appendix B.2 (11n − 24 bound) | `tct/worst.py` (`priceW`), `tct/check_thm11.py` | |
| Section 9, Appendix C.8 (general planar graphs) | `tct/tct.py` (argument `H=`), `tct/test_all.py`, `tct/measure_general.py` | |
| Appendix C.9 (worst case without offsets) | `tct/worst.py`, `worst_exhaustive.py`, `adversary.py`, `adversary_big.py`, `families.py`, `lazy3.py`, `lazy4.py`, `lazy5.py`, `minimax4.py`, `minimax5.py` | |
| Appendix C.10 (exhaustive runs) | `tct/plantri_suite.py`, `tct/run_suite_newrule.sh`; the 32 local situations: `tct/coverage.py`, `tct/one_big.py` | logs `p11_*.log` … `p14_*.log`, `plantri_results_newrule.log` |
| Section 11.1 (distances inside a TC) | `experiments/distances_routing/strip_dist.py`, `ring_check.py`, `switch_walk.py`, `rate.py` | one-pass rule checked against breadth-first search |
| Section 11.2 (bounds for pairs) | `experiments/distances_routing/pair_bound.py`, `timing.py` | results in `pair_bound.json` |
| Section 11.3 (routing) | `experiments/distances_routing/routing_study.py`, `routing_open.py` | results in `routing_study.json`, `routing_open.json` |
| Section 7, M(T) | `experiments/distances_routing/tct_rec.py`, `tct_tree.py`, `tct_code.py`, `mop.py` | tree form of the code and the relation graph M(T); `mt_bench.py` codes the Section 8.1 benchmark graphs with it (log `mt_bench.log`; not in the paper) |
| Appendix D (three dimensions) | `3d/tct3d/` (prototype, D.3–D.5, report `report3d.md`), `3d/th/` (Theorem 22, shell checks), `3d/th3d/` (M(T) in 3D, report `report.md`) | |

## Figures

| Figure | Script | Image |
| --- | --- | --- |
| 1 | `figures/depthmap/draw_10k.py` with `figures/depthmap/data/original10k_*.pkl` (exact redraw; see below) | `figures/figure1_10000.png` |
| 2 | `figures/fig1.py` | `fig1_strip.svg` / `.png` |
| 3 | `figures/fig2_steps.py` | `fig2_steps_3x5.svg` / `.png` |
| 4 | `figures/fig2d.py` | `fig2_root.svg` / `.png` |
| 5, 6, 7 | `figures/lemma_figs.py` | `lemma1`, `lemma2`, `lemma3` `.svg` / `.png` |
| 8 | `figures/discovery_fig.py` | `discovery.svg` / `.png` |
| 9 | `figures/lemma4_fig.py` | `lemma4.svg` / `.png` |
| 10 | `figures/ball_fig.py` (runs the TCT, valence and Edgebreaker coders; asserts that the TCT prefix is exactly the ball) | `ball_prefix.svg` / `.png` |
| 11 | `figures/fig3.py` | `fig3_deep.svg` / `.png` |
| 12 | `figures/fig4.py` | `fig4_relations.svg` / `.png` |
| 13 | `figures/coder_fig.py` (recomputes the face symbols of Figure 11 from `ex.json` and checks them against its word) | `coder_example.svg` / `.png` |
| 14 | `figures/route_fig.py` (computes the route and the shortest path on the drawn graph) | `route.svg` / `.png` |
| 15 | `figures/fig5.py` | `fig5_cases.svg` / `.png` |
| 16 | `figures/extremes.py` | `extremes_n15.png` |

The WG version numbers the figures differently. WG figure → figure in this table: 1 → 1, 2 → 2, 3 → 3, 4 → 4, 5 → 11, 6 → 12, 7 → 5, 8 → 6, 9 → 7, 10 → 8, 11 → 13, 12 → 15, 13 → 16, 14 → 9, 15 → 10, 16 → 14.

Figure 1 shows a fixed random triangulation with 10,000 vertices. Its graph (faces, root, v0) and its final layout are in `figures/depthmap/data/`, so the picture can be redrawn exactly. Run this inside `figures/depthmap/`:

```
python draw_10k.py data/original10k_final.pkl original10k.png --graph=data/original10k_graph.pkl --no-base "--title=Biggie: random triangulation, 10,000 vertices"
```

The rest of the kit (`depthmap.py`, its own README) makes new pictures of the same kind from a seed. The same seed gives a similar, not identical, picture. The SVG files are converted with `rsvg-convert -w 3200` (Figure 3) or `-w 2200` (the others).

## Licence

Code: MIT licence (`LICENSE`). Data, logs and figures: Creative Commons Attribution 4.0 (`LICENSE-DATA`).
If you use this work, please cite the paper (see `CITATION.cff`).
