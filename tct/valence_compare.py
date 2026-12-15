# valence_compare.py  version 1.1  (2026-12-13: usage lines for the public release)
"""Benchmark: valence coders (valence_baseline.py; Touma-Gotsman conquest 'tg' and Alliez-Desbrun
adaptive conquest 'ad') against the TCT peeling coder (lazy2 + model2) and Edgebreaker (eb2), all
with the same cm2 machinery, the same graphs and the same root darts.
  python3 valence_compare.py [n=10000] [roots=12]
Table 1 (bits per vertex, benchmark root of graphs2.bench_graph):
  TG KT / TG CM   Touma-Gotsman conquest, one KT context per decision / cm2 mixing + APM
  AD KT / AD CM   adaptive conquest (focus = fewest free edges), same
  bytes           AD CM through the real arithmetic coder, decoded back and compared
  H0(val)         order-0 entropy of the valence sequence (reference only: the cost of the valences
                  alone with a static, perfectly known distribution and no split information)
  TCT CM          lazy2 + model2 with cm2 mixing + APM + tied2 (the paper's numbers)
  EB +LR          Edgebreaker, eb2.eb_cost(..., lr=True)
Table 2: mean / sd over `roots` random root darts (every second run on the mirror image),
identical darts for AD and TCT.
Table 3: where the valence coder's bits go (AD CM, benchmark root)."""
import sys, math, random, statistics as st
from collections import Counter
from graphs2 import bench_graph, KINDS
from lazy2 import tct_run
from model2 import Model
from cm2 import Engine, ArithEncoder, ArithDecoder
from edgebreaker import clers
from eb2 import eb_cost
from test_all import mirror
from valence_baseline import valence_run, VModel


def ad_bytes(f, r, v0):
    enc = ArithEncoder(); m = VModel(engine=Engine('cm', coder=enc), focus='ad')
    c = valence_run(m, f, r, v0, focus='ad'); data = enc.finish()
    d = valence_run(VModel(engine=Engine('cm', coder=ArithDecoder(data)), focus='ad'), focus='ad')
    lab = c['lab']
    assert {frozenset(lab[v] for v in x) for x in f} == {frozenset(x) for x in d['faces']}, 'decode mismatch'
    return 8 * len(data)


def h0_valence(f):
    deg = Counter(v for t in f for v in t); c = Counter(deg.values()); n = len(deg)
    return -sum(k * math.log2(k / n) for k in c.values()) / n


GROUPS = [('valences (v6?, v>6?, vu)', ('v6?', 'v>6?', 'vu')), ('ADD vs other (add?)', ('add?',)),
          ('split position (spl)', ('spl',)), ('P / S2 flags', ('p?', 's2?'))]

if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    tries = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    print(f'n = {n}, bits per vertex, benchmark root')
    print(f"{'family':8s} | {'TG KT':>6s} {'TG CM':>6s} | {'AD KT':>6s} {'AD CM':>6s} {'bytes':>6s} | {'H0(val)':>7s} | {'TCT CM':>6s} | {'EB +LR':>6s} | splits TG / AD")
    AD = {}
    for kind in KINDS:
        f, r, v0 = bench_graph(kind, n); row = {}
        for fo in ('tg', 'ad'):
            for mode in ('kt', 'cm'):
                m = VModel(mode, focus=fo); c = valence_run(m, f, r, v0, focus=fo)
                row[fo, mode] = m.bits() / n; row[fo, 'splits'] = c['stats']['splits']
                if fo == 'ad' and mode == 'cm': AD[kind] = m
        nb = ad_bytes(f, r, v0)
        T = Model(mode='cm'); tct_run(T, f, r, v0)
        e = eb_cost(clers(f, 0), 'cm', lr=True).total() / n
        print(f"{kind:8s} | {row['tg','kt']:6.3f} {row['tg','cm']:6.3f} | {row['ad','kt']:6.3f} {row['ad','cm']:6.3f} {nb/n:6.3f} | "
              f"{h0_valence(f):7.3f} | {T.bits()/n:6.3f} | {e:6.3f} | {row['tg','splits']} / {row['ad','splits']}", flush=True)
    print(f'\n{tries} random root darts (alternately mirrored), mean / sd, bits per vertex')
    for kind in KINDS:
        f, r, v0 = bench_graph(kind, n); rng = random.Random(1); a = []; t = []
        for i in range(tries):
            g = mirror(f) if i % 2 else f
            x, y, _ = rng.choice(g)
            M = VModel('cm', focus='ad'); valence_run(M, g, x, y, focus='ad'); a.append(M.bits() / n)
            M = Model(mode='cm'); tct_run(M, g, x, y); t.append(M.bits() / n)
        d = [p - q for p, q in zip(a, t)]
        print(f'{kind:8s} AD {st.mean(a):.4f} sd {st.pstdev(a):.4f} | TCT {st.mean(t):.4f} sd {st.pstdev(t):.4f} | '
              f'AD - TCT per root: mean {st.mean(d):+.4f} min {min(d):+.4f} max {max(d):+.4f}', flush=True)
    print('\nwhere the AD valence coder spends its bits (bits per vertex, benchmark root)')
    print(f"{'decision class':28s} " + ' '.join(f'{k:>9s}' for k in KINDS))
    for lab, ks in GROUPS:
        print(f'{lab:28s} ' + ' '.join(f'{sum(AD[k].E.bits.get(x, 0.0) for x in ks) / n:9.3f}' for k in KINDS))
