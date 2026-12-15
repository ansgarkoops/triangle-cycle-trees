# test_code.py  version 1.0  (2026-11-28)
"""Round-trip tests for the bit stream (tct_code): compress to bytes, decompress, compare exactly.

    python3 test_code.py 10       # every plantri triangulation with 4..10 vertices, every root dart,
                                  # then large random graphs
"""
import sys, time
from tct import third_map
from tct_code import check_bytes
from tct_viz import plantri_graphs, uniform_graph, hull_graph, stacked_graph, nested_graph

nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
for n in range(4, nmax + 1):
    t = time.time(); G = plantri_graphs(n); runs = 0; tot = 0
    for f in G:
        for r, v0 in third_map(f):
            tot += check_bytes(f, r, v0); runs += 1
    print(f'n={n}: {runs} rooted encodings decompressed exactly, mean {tot / runs:.1f} bytes ({time.time() - t:.0f}s)', flush=True)
for name, mk in [('uniform', uniform_graph), ('hull', lambda n, s: hull_graph(n, s)[0]), ('stacked', stacked_graph)]:
    for s in range(2):
        f = mk(3000, s); r, v0, _ = f[3]
        b = check_bytes(f, r, v0)
        print(f'{name} 3000 seed {s}: {b} bytes = {8 * b / 3000:.2f} bits/vertex, decompressed exactly', flush=True)
f = nested_graph(200); print('nested 200:', check_bytes(f, *f[0][:2]), 'bytes, decompressed exactly')
