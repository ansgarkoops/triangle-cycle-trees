<!-- README.md (experiments/flip_samples)  version 1.0  (2026-12-30) -->
# Random triangulations from an edge-flip chain: routing stretch and the operad check

These scripts produce the route stretch of Section 11.3, the best-landing-point runs of "Where the error sits"
(Section 11.3, Appendix B.2) and the grafting check of the operad in Appendix E.2 (section and appendix numbers of the arXiv version).

## Samples

`flip.c` draws random simple triangulations of the sphere with a Markov chain of random edge flips. The move is
symmetric, so the chain converges to the uniform distribution on vertex-labelled triangulations, which is the
uniform distribution on rooted maps. `sample.py` runs it, roots each sample at a uniformly random vertex and writes
`sample_<n>.json` (roots and summary rows, included here) and `sample_<n>_faces.json` (all faces; too large for
GitHub, so not included: regenerate it with the commands below; the output is identical, byte for byte).

```
gcc -O2 -o flip flip.c
python3 sample.py 100    4000 500 20 11
python3 sample.py 1000   1000 500 50 12
python3 sample.py 10000   300 500 50 13
python3 sample.py 100000   50 500 50 21     # about 2 minutes per sample; the routing runs use only the first 8
```

Arguments: n, number of samples, burn-in flips per vertex, flips per vertex between samples, seed.
The chain is sequential, so a run with fewer samples gives the same first samples.

## Routing (Section 11.3)

```
python3 route_morse.py 1000   100 200 7     # 100 graphs x 200 pairs
python3 route_morse.py 10000   20 150 7     # 20 graphs x 150 pairs
python3 route_morse.py 100000   8 500 11    # 8 graphs x 500 pairs
python3 stretch_stats.py 1000 10000 100000       > stretch_stats.log
python3 route_morse_report.py 1000 10000 100000  > route_morse_report.log
```

Arguments of `route_morse.py`: n, graphs, pairs per graph, seed. Results: `route_morse_<n>.json`, one record per
pair (`fixed` = the route of the paper, `best` = best landing points, `pass_` = with routes over shared passes,
`high` = every shortest path climbs above both ends). `stretch_stats.log` has the medians quoted in the paper
(1.09 at n = 10⁴, 1.14 at n = 10⁵).

## Operad grafting check (Appendix E.2)

```
python3 graft_test.py 100 400 2     > graft_test_100.log
python3 graft_test.py 1000 400 2    > graft_test_1000.log
python3 graft_control.py 100 400 2  > graft_control_100.log
python3 graft_control.py 1000 400 2 > graft_control_1000.log
```

`graft_test.py` glues the filling of a pocket of one triangulation into a pocket of another with the same lining
length, p₀ to p₀, re-encodes and compares with the grafted TC tree: 800 of 800 equal, linings of length 3 to 36.
`graft_control.py` shifts the lining by one position before gluing: the tree then changes in 521 of 800 cases (65%).
`tct_graft.py` is the encoder with the lining kept in each TC record.

## Other files

`stats_core.py`, `seqs.py`, `enum_tri.py`, `tct_mop.py` and `tct.py` are the helpers that `sample.py` imports
(`tct.py` here is a copy of `tct/tct.py` with a per-TC record; keep the two folders apart).
