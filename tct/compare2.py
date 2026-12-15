"""Final benchmark: TCT (lazy-Y before / lazy2 after) against Edgebreaker, same graphs as compare_eb.py.
  python3 compare2.py [n=10000]
Columns (bits per vertex):
  TCT before        lazy.py + measure_lazy.lazy_total (KT)
  TCT lazy2 KT      new symbol design, one KT context per binary decision
  TCT lazy2 CM      same symbols, cm2.Engine context mixing (no product-form predictor)
  TCT lazy2 CM+P    + product-form location predictor (tied2); 'bytes' = real arithmetic-coded file, decoded back
  EB KT best k      original baseline: 5-ary adaptive KT on the CLERS string, best order k in 0..6
  EB KT sel         binarised CLERS, one KT context per decision chosen by the same greedy search as TCT's
  EB CM hist        cm2.Engine mixing the order-1..6 histories
  EB CM sel         cm2.Engine with the contexts selected by the same greedy search (histories + decoder view)
  EB CM sel+LR      + parametric predictor (online logistic regression) through the same ext-input interface
"""
import sys, time
from graphs2 import bench_graph, KINDS
from edgebreaker import clers
from measure import adaptive
from lazy import encode_lazy
from measure_lazy import lazy_total
from lazy2 import tct_run
from model2 import Model
from cm2 import Engine, ArithEncoder, ArithDecoder
from eb2 import eb_cost, HIST_SPEC


def tct_bytes(f, r, v0):
    """real arithmetic coding round trip; returns (bits, ideal bits)"""
    enc = ArithEncoder(); e1 = Engine('cm', coder=enc)
    c = tct_run(Model(e1), f, r, v0)
    data = enc.finish()
    d = tct_run(Model(Engine('cm', coder=ArithDecoder(data))))
    lab = c['lab']
    assert {frozenset(lab[v] for v in x) for x in f} == {frozenset(x) for x in d['faces']}, 'decode mismatch'
    return 8 * len(data), e1.total()


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    print(f'n = {n}, bits per vertex')
    print(f"{'family':8s} | {'TCT before':>10s} {'lazy2 KT':>9s} {'lazy2 CM':>9s} {'CM+P':>7s} {'bytes':>7s} | {'EB KT best k':>13s} {'EB KT sel':>9s} {'EB CM hist':>10s} {'EB CM sel':>9s} {'sel+LR':>7s}")
    for kind in KINDS:
        f, r, v0 = bench_graph(kind, n)
        before = sum(lazy_total(encode_lazy(f, r, v0)).values()) / n
        K = Model(mode='kt'); tct_run(K, f, r, v0)
        nbits, ideal = tct_bytes(f, r, v0)
        C = Model(mode='cm', tied=False); tct_run(C, f, r, v0)
        s = clers(f, 0)
        eb = {k: adaptive(s, k) / n for k in range(0, 7)}
        kb = min(eb, key=eb.get)
        print(f"{kind:8s} | {before:10.3f} {K.bits()/n:9.3f} {C.bits()/n:9.3f} {ideal/n:7.3f} {nbits/n:7.3f} | {eb[kb]:9.3f} (k={kb}) {eb_cost(s, 'kt').total()/n:9.3f} "
              f"{eb_cost(s, 'cm', HIST_SPEC).total()/n:10.3f} {eb_cost(s, 'cm').total()/n:9.3f} {eb_cost(s, 'cm', lr=True).total()/n:7.3f}", flush=True)
