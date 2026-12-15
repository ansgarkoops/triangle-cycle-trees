# test_valence.py  version 1.1  (2026-12-13: usage lines for the public release)
"""Round trips for valence_baseline (both focus rules).
  python3 test_valence.py [nmax=10]
Exhaustive: every triangulation n = 4..nmax, every dart, both orientations.
Random: hull / flip-mixed / stacked / nested, n <= 400, from decisions and from real bytes."""
import sys, random, numpy as np
from enum_tri import all_triangulations
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from test_all import mirror
from valence_baseline import valence_run, VModel, Recorder
from cm2 import Engine, ArithEncoder, ArithDecoder


class Replay:
    """decoder fed from the encoder's recorded decisions"""
    def __init__(self, bits): self.bits = list(bits); self.i = 0
    def dec(self, kind, F, y):
        y = self.bits[self.i]; self.i += 1; return y


def check(f, r, v0, focus, real_bytes=False):
    R = Recorder()
    # encode recording the bit sequence in order
    seq = []
    class Rec(Recorder):
        def dec(s, kind, F, y): seq.append((kind, F, y)); return y
    c = valence_run(Rec(), f, r, v0, focus=focus)
    n = len({v for t in f for v in t})
    assert len(c['faces']) == 2 * n - 4, 'face count'
    lab = c['lab']
    want = {frozenset(lab[v] for v in x) for x in f}
    d = valence_run(Replay([y for _, _, y in seq]), focus=focus)
    assert {frozenset(x) for x in d['faces']} == want, 'decode mismatch (replay)'
    # decoder sees the same features
    seq2 = []
    it = iter([y for _, _, y in seq])
    class Rec2:
        def dec(s, kind, F, y): seq2.append((kind, F)); return next(it)
    valence_run(Rec2(), focus=focus)
    assert seq2 == [(k, F) for k, F, _ in seq], 'context trace differs'
    if real_bytes:
        enc = ArithEncoder(); m = VModel(engine=Engine('cm', coder=enc))
        valence_run(m, f, r, v0, focus=focus); data = enc.finish()
        d2 = valence_run(VModel(engine=Engine('cm', coder=ArithDecoder(data))), focus=focus)
        assert {frozenset(x) for x in d2['faces']} == want, 'decode mismatch (bytes)'
    return c['stats']


if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    runs = 0; splits = 0; s2p = 0
    for n in range(4, nmax + 1):
        tris = all_triangulations(n); k = 0
        for f0 in tris:
            for f in (f0, mirror(f0)):
                for a, b, c in f:
                    for (r, v0) in ((a, b), (b, c), (c, a)):
                        for focus in ('tg', 'tgs', 'ad'):
                            st = check(f, r, v0, focus); runs += 1; k += 1
                            splits += st['splits']; s2p += st['p'] + st['s2'] - st['forced']
        print(f'n={n}: {len(tris)} triangulations, {k} rooted runs OK', flush=True)
    rng = random.Random(5); nr = np.random.default_rng(5); kr = 0
    for it in range(40):
        n = rng.choice([20, 50, 120, 400])
        g = rng.randrange(4)
        if g == 0: f = sphere_hull(n, nr)
        elif g == 1: f = flip_mix(sphere_hull(n, nr), 30 * n, rng)
        elif g == 2: f = stacked(n, rng)
        else: f = nested_triangles(rng.choice([5, 20, 60]))
        if rng.random() < 0.5: f = mirror(f)
        r, v0, _ = rng.choice(f)
        for focus in ('tg', 'tgs', 'ad'):
            st = check(f, r, v0, focus, real_bytes=(it % 4 == 0)); kr += 1
            splits += st['splits']
    print(f'random: {kr} runs OK (every 4th graph also decoded from real arithmetic-coded bytes)')
    print(f'total {runs + kr} runs; splits exercised {splits}; unforced P/S2 exercised {s2p}')
