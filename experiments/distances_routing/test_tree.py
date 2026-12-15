# test_tree.py  version 1.0  (2026-11-28)
"""Round-trip tests for tct_tree: encode, decode, compare face sets exactly.

    python3 test_tree.py 11       # every plantri triangulation with 4..11 vertices, every root dart,
                                  # then large random graphs (build plantri first, see README)
"""
import sys, time
from tct import third_map
from tct_tree import check
from tct_viz import plantri_graphs, uniform_graph, hull_graph, stacked_graph, nested_graph, octahedron

nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
for n in range(4, nmax + 1):
    t = time.time(); G = plantri_graphs(n); runs = 0
    for f in G:
        for r, v0 in third_map(f):
            check(f, r, v0); runs += 1
    print(f'n={n}: {len(G)} triangulations, {runs} rooted encodings, all decoded exactly ({time.time() - t:.0f}s)', flush=True)
fams = [('octahedron', lambda s: octahedron()), ('uniform 3000', lambda s: uniform_graph(3000, s)),
        ('hull 3000', lambda s: hull_graph(3000, s)[0]), ('stacked 3000', lambda s: stacked_graph(3000, s)),
        ('nested 200', lambda s: nested_graph(200))]
for name, mk in fams:
    for s in range(3):
        f = mk(s)
        for i in (0, 5, 17):
            r, v0, _ = f[i % len(f)]; check(f, r, v0)
    print(f'{name}: 3 graphs x 3 roots decoded exactly', flush=True)
