"""Round-trip / decoder-reproducibility tests for layer_baseline (+ cm2).
  python3 test_layer.py [nmax=9]
Per run: (1) encode with a traced engine, decode with a fresh traced engine from the recorded
binary decisions (sometimes real arithmetic-coded bytes) -> identical graph and identical
context trace; (2) depth == BFS distance; (3) prefix property: the faces decoded up to the end
of the bubbles of layer k are exactly the faces of the ball of radius k, and the vertices
decoded by then are exactly those at distance <= k."""
import random, sys, time, numpy as np
from layer_baseline import layer_run, LModel
from cm2 import Engine, ArithEncoder, ArithDecoder
from tct import third_map
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from enum_tri import all_triangulations
from test_all import bfs, mirror
from test_lazy2 import BitTape

STAT = {'runs': 0, 'branching': 0, 'bubbles': 0, 'late_bubbles': 0, 'chords': 0}


def check(f, r, v0, mode='cm', arith=False):
    tape = ArithEncoder() if arith else BitTape()
    e1 = Engine(mode=mode, coder=tape, log=True)
    c = layer_run(LModel(e1), f, r, v0)
    src = ArithDecoder(tape.finish()) if arith else BitTape(tape.bits)
    e2 = Engine(mode=mode, coder=src, log=True)
    d = layer_run(LModel(e2))
    lab = c['lab']
    assert {frozenset(lab[v] for v in x) for x in f} == {frozenset(x) for x in d['faces']}, 'decode mismatch'
    assert e1.log == e2.log, 'context trace differs between encoder and decoder'
    assert abs(e1.total() - e2.total()) < 1e-6
    dist = bfs(f, r)
    assert all(c['depth'][lab[v]] == dist[v] for v in dist), 'depth != distance'
    assert d['depth'] == c['depth'] and d['marks'] == c['marks']
    real = c['real']
    for k, mk in d['marks'].items():
        if k == 0: continue
        m1, m2 = mk
        upto = {frozenset(x) for x in f if min(dist[v] for v in x) <= k}
        got = {frozenset(real[v] for v in x) for x in d['faces'][:m2]}
        assert got == upto, f'prefix through layer {k} != faces with min distance <= {k}'
        ball = {frozenset(x) for x in f if max(dist[v] for v in x) <= k}
        assert ball <= got, 'ball of radius k not decoded'
        vs = {v for x in d['faces'][:m1] for v in x}
        assert sorted(real[v] for v in vs) == sorted(v for v in dist if dist[v] <= k), 'ball vertices'
    STAT['runs'] += 1
    for key in STAT:
        if key != 'runs': STAT[key] += c['stats'].get(key, 0)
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
        print(f'layer n={n}: {k} rooted runs OK [{time.time()-t:.0f}s]  {STAT}', flush=True)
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
        for g in (nested_triangles(m), mirror(nested_triangles(m))):
            for (a, b_) in list(third_map(g))[:12]:
                check(g, a, b_, arith=True); k += 1
    print(f'layer random OK: {k} runs (hull / flip-mixed / stacked / nested, n <= 300); exhaustive total {total}  {STAT}')
