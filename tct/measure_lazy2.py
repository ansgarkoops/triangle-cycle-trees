"""Coded size of lazy2 on the benchmark graphs.  python3 measure_lazy2.py [n=10000] [kt|cm]"""
import sys, time
from graphs2 import bench_graph, KINDS
from lazy2 import tct_run
from model2 import Model


def measure(kind, n, mode='cm', **kw):
    f, r, v0 = bench_graph(kind, n)
    M = Model(mode=mode, **kw); tct_run(M, f, r, v0)
    return M.E


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    modes = sys.argv[2:] or ['kt', 'cm']
    for kind in KINDS:
        for mode in modes:
            t = time.time(); E = measure(kind, n, mode)
            print(f"{kind:8s} n={n} {mode}: {E.total()/n:.3f}  [" + ' '.join(f'{k}={v/n:.3f}' for k, v in E.bits.items())
                  + f"]  ({time.time()-t:.1f}s)", flush=True)
