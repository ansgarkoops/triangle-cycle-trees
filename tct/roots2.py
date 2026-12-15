"""How much could a search over the root buy?  TCT: random root darts (+ mirror image);
Edgebreaker: random start triangles (+ mirror image).  python3 roots2.py [n=10000] [tries=16]"""
import sys, random, statistics as st
from graphs2 import bench_graph, KINDS
from lazy2 import tct_run
from model2 import Model
from edgebreaker import clers
from eb2 import eb_cost
from test_all import mirror

if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    tries = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    for kind in KINDS:
        f, r, v0 = bench_graph(kind, n); rng = random.Random(1); t = []; e = []
        for i in range(tries):
            g = mirror(f) if i % 2 else f
            a, b, _ = rng.choice(g)
            M = Model(mode='cm'); tct_run(M, g, a, b); t.append(M.bits() / n)
            e.append(eb_cost(clers(g, rng.randrange(len(g))), 'cm', lr=True).total() / n)
        hdr = 2 * (tries.bit_length()) / n
        print(f'{kind:8s} TCT mean {st.mean(t):.4f} sd {st.pstdev(t):.4f} min {min(t):.4f} | EB mean {st.mean(e):.4f} sd {st.pstdev(e):.4f} min {min(e):.4f}'
              f'   (no header needed: the decoder does not use the root identity)', flush=True)
