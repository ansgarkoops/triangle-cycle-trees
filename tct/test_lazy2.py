"""Round-trip / decoder-reproducibility tests for lazy2 (+ model2, cm2).
  python3 test_lazy2.py [nmax=9]
For every run: (1) encode with a traced engine, decode with a fresh traced engine from the
recorded binary decisions -> identical graph, identical context trace; (2) depth == BFS distance;
(3) the excluded / forced decisions are asserted inside lazy2.tct_run and model2."""
import random, sys, time, numpy as np
from lazy2 import tct_run
from model2 import Model
from cm2 import Engine, ArithEncoder, ArithDecoder
from tct import third_map
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from enum_tri import all_triangulations
from test_all import bfs, mirror


class BitTape:
    """stands in for the arithmetic coder: records / replays the raw binary decisions"""
    def __init__(self, bits=None): self.bits = [] if bits is None else bits; self.i = 0
    def encode(self, y, p16): self.bits.append(y)
    def decode(self, p16): self.i += 1; return self.bits[self.i - 1]


def check(f, r, v0, mode='cm', arith=False):
    tape = ArithEncoder() if arith else BitTape()
    e1 = Engine(mode=mode, coder=tape, log=True)
    c = tct_run(Model(e1), f, r, v0)
    src = ArithDecoder(tape.finish()) if arith else BitTape(tape.bits)
    e2 = Engine(mode=mode, coder=src, log=True)
    d = tct_run(Model(e2))
    lab = c['lab']
    assert {frozenset(lab[v] for v in x) for x in f} == {frozenset(x) for x in d['faces']}, 'decode mismatch'
    assert e1.log == e2.log, 'context trace differs between encoder and decoder'
    assert abs(e1.total() - e2.total()) < 1e-6
    dist = bfs(f, r)
    assert all(c['depth'][lab[v]] == dist[v] for v in dist), 'depth != distance'
    assert d['depth'] == c['depth']
    return c, e1


if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    total = 0
    for n in range(4, nmax + 1):
        t = time.time(); k = 0
        for f in all_triangulations(n):
            for g in (f, mirror(f)):
                for (r, v0) in third_map(g):
                    check(g, r, v0, mode='cm' if k % 2 else 'kt', arith=(k % 7 == 0)); k += 1
        total += k
        print(f'lazy2 n={n}: {k} rooted runs OK [{time.time()-t:.0f}s]', flush=True)
    rng = random.Random(5); nr = np.random.default_rng(5); k = 0
    for i in range(300):
        n = rng.choice([20, 80, 300]); kind = rng.choice('hfs')
        f = sphere_hull(n, nr)
        if kind == 'f': f = flip_mix(f, 30 * n, rng)
        if kind == 's': f = stacked(n, rng)
        g = mirror(f) if i % 2 else f
        a, b_, _ = rng.choice(g)
        check(g, a, b_, mode='cm', arith=True); check(g, a, b_, mode='kt', arith=False); k += 2
    for m in (2, 5, 40):
        check(nested_triangles(m), 0, 1, arith=True); k += 1
    print(f'lazy2 random OK: {k} runs (hull / flip-mixed / stacked / nested, n <= 300); exhaustive total {total}')
