"""Benchmark: BFS-layer baseline (Bajaj-style, layer_baseline.py) against the TCT peeling coder
(lazy2 + model2) and Edgebreaker (eb2), all with the same cm2 machinery, same graphs and roots.
  python3 layer_compare.py [n=10000] [roots=12]
Table 1 (bits per vertex, benchmark root of graphs2.bench_graph):
  Layer KT      one KT context per binary decision (ctxs[0] of spec_layer)
  Layer CM      cm2 mixing + APM + product-form location predictor (tied2)   -- same as TCT's column
  bytes         Layer CM through the real arithmetic coder, decoded back and compared
  TCT CM        lazy2 + model2, cm2 mixing + APM + tied2 (the paper's numbers)
  EB CM sel, EB +LR   Edgebreaker with the same machinery (eb2.eb_cost, selected contexts / + LR input)
Table 2: mean and population sd over `roots` random root darts (every second run on the mirror
image), identical darts for Layer and TCT (roots2.py style).
Table 3: where the bits go, bits per vertex by decision class, TCT vs Layer (benchmark root)."""
import sys, random, statistics as st
from graphs2 import bench_graph, KINDS
from layer_baseline import layer_run, LModel
from lazy2 import tct_run
from model2 import Model
from cm2 import Engine, ArithEncoder, ArithDecoder
from edgebreaker import clers
from eb2 import eb_cost
from test_all import mirror


class TModel(Model):
    """model2.Model that books bits per decision class (no change to the coding)"""
    def __init__(self, **kw): Model.__init__(self, **kw); self.book = {}
    def dec(self, kind, F, y, ext=None):
        b0 = self.E.total(); y = Model.dec(self, kind, F, y, ext)
        key = ('start' if F[0] == 1 else 'strip', kind) if kind != 'loc' else ('start' if F[0] == 2 else 'strip', ('loc', F[0]))
        self.book[key] = self.book.get(key, 0.0) + self.E.total() - b0
        return y


CLASSES = [  # label, TCT keys, Layer keys
    ('region start N? / bubble flags', [('start', 'N?')], [('bubble', 'N?'), ('bubble-chord', 'N?')]),
    ('T / bubble positions', [('start', ('loc', 2))], [('bubble', ('loc', 2)), ('bubble-chord', ('loc', 2))]),
    ('new vertex? (N)', [('strip', 'N?')], [('strip', 'N?')]),
    ('side (contour vs child)', [('strip', 'side')], [('strip', 'side')]),
    ('contour offset L(d)', [('strip', ('loc', 0))], [('strip', ('loc', 0))]),
    ('return rank P(q)', [('strip', ('loc', 1))], [('strip', ('loc', 1))]),
]


def layer_bytes(f, r, v0):
    enc = ArithEncoder(); e1 = Engine('cm', coder=enc)
    c = layer_run(LModel(e1), f, r, v0)
    data = enc.finish()
    d = layer_run(LModel(Engine('cm', coder=ArithDecoder(data))))
    lab = c['lab']
    assert {frozenset(lab[v] for v in x) for x in f} == {frozenset(x) for x in d['faces']}, 'decode mismatch'
    return 8 * len(data)


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    tries = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    rows = {}
    print(f'n = {n}, bits per vertex, benchmark root')
    print(f"{'family':8s} | {'Layer KT':>8s} {'Layer CM':>8s} {'bytes':>7s} | {'TCT CM':>7s} | {'EB CM sel':>9s} {'EB +LR':>7s} | stats")
    for kind in KINDS:
        f, r, v0 = bench_graph(kind, n)
        K = LModel(mode='kt'); layer_run(K, f, r, v0)
        L = LModel(mode='cm'); res = layer_run(L, f, r, v0)
        T = TModel(mode='cm'); tct_run(T, f, r, v0)
        nb = layer_bytes(f, r, v0)
        s = clers(f, 0)
        e1 = eb_cost(s, 'cm').total(); e2 = eb_cost(s, 'cm', lr=True).total()
        rows[kind] = (L, T)
        print(f"{kind:8s} | {K.bits()/n:8.3f} {L.bits()/n:8.3f} {nb/n:7.3f} | {T.bits()/n:7.3f} | {e1/n:9.3f} {e2/n:7.3f} | {res['stats']}", flush=True)
    print(f'\n{tries} random root darts (alternately mirrored), mean / sd, bits per vertex')
    for kind in KINDS:
        f, r, v0 = bench_graph(kind, n); rng = random.Random(1); a = []; t = []
        for i in range(tries):
            g = mirror(f) if i % 2 else f
            x, y, _ = rng.choice(g)
            M = LModel(mode='cm'); layer_run(M, g, x, y); a.append(M.bits() / n)
            M = Model(mode='cm'); tct_run(M, g, x, y); t.append(M.bits() / n)
        d = [p - q for p, q in zip(a, t)]
        print(f'{kind:8s} Layer {st.mean(a):.4f} sd {st.pstdev(a):.4f} | TCT {st.mean(t):.4f} sd {st.pstdev(t):.4f} | '
              f'Layer - TCT per root: mean {st.mean(d):+.4f} min {min(d):+.4f} max {max(d):+.4f}', flush=True)
    print('\nwhere the bits go (bits per vertex, benchmark root): TCT / Layer / difference')
    print(f"{'decision class':32s} " + ' '.join(f'{k:>24s}' for k in KINDS))
    for lab, tk, lk in CLASSES:
        cells = []
        for kind in KINDS:
            L, T = rows[kind]
            a = sum(T.book.get(x, 0.0) for x in tk) / n; b = sum(L.book.get(x, 0.0) for x in lk) / n
            cells.append(f'{a:6.3f} {b:6.3f} {b - a:+7.3f}')
        print(f'{lab:32s} ' + ' '.join(f'{c:>24s}' for c in cells))
    cells = []
    for kind in KINDS:
        L, T = rows[kind]
        cells.append(f'{T.bits()/n:6.3f} {L.bits()/n:6.3f} {(L.bits()-T.bits())/n:+7.3f}')
    print(f"{'total (incl. root degree)':32s} " + ' '.join(f'{c:>24s}' for c in cells))
