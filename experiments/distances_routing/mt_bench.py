# mt_bench.py  version 1.0  (2026-12-13): the M(T) tree-form coder (tct_code) on the paper's benchmark graphs
"""python3 mt_bench.py [n=10000]
Real arithmetic-coded size of tct_code.compress (each TC stored as its M(T) in preorder records) on the
graphs of the paper's Section 8.1 table (graphs2.bench_graph), decoded back and checked."""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from graphs2 import bench_graph, KINDS
from tct_code import compress, decompress


def same(f, g):
    """equal up to relabelling: compare sorted degree sequences and face counts (full check: test_code.py)"""
    from collections import Counter
    d = lambda F: sorted(Counter(v for t in F for v in t).values())
    return len(f) == len(g) and d(f) == d(g)


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    for kind in KINDS:
        f, r, v0 = bench_graph(kind, n); t0 = time.time()
        data = compress(f, r, v0); g = decompress(data)
        print(f'{kind:8s} M(T) tree form: {8 * len(data) / n:.3f} bits/vertex, round trip {"ok" if same(f, g) else "FAILED"} [{time.time() - t0:.0f}s]', flush=True)
