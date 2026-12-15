# measure_tree.py  version 1.1  (2026-11-28)
"""Size of the tree form against the paper's streams, in bits per vertex.

  tree form    ACTUAL size: bytes from tct_code.compress (real arithmetic coder), times 8 / vertices
  paper        ESTIMATE: ideal code length of an adaptive arithmetic coder on tct.encode's streams
               (syms, pops, parens, cells), counts per context with start-up prior 1/2 per symbol.
               It is given the best of five context choices: none, its own sym_ctx, and three
               coarser ones; pops and parens as described in paper_bits(). A real coder adds a few
               bits per stream to an estimate, so this favours the paper slightly.

    python3 measure_tree.py 12000 1 2      # vertices, then the seeds to use
The contexts of the tree form were chosen on seed 0; use other seeds for a fair comparison.
"""
import math, sys
from collections import defaultdict, Counter
from tct import encode
from tct_code import compress

CAP = 15


class Cost:
    def __init__(self, alpha): self.alpha = alpha; self.tab = defaultdict(Counter); self.bits = 0.0

    def put(self, x, ctx=None):
        if isinstance(x, int) and x >= CAP:              # escape large integers with Elias gamma
            g = x - CAP + 1
            self.bits += 2 * int(math.log2(g)) + 1; x = CAP
        t = self.tab[ctx]; n = sum(t.values())
        self.bits += -math.log2((t[x] + 0.5) / (n + 0.5 * self.alpha)); t[x] += 1


SYM_CTX = {
    'none': lambda c: None,
    'paper sym_ctx': lambda c: c,
    'deg p, ones': lambda c: (c[1], c[2]),
    'deg p, ones, deg c': lambda c: (c[1], c[2], c[3]),
    'ones, at p0': lambda c: (c[2], c[4]),
}


def paper_bits(code, sel):
    S, pops, Pp, Ce = Cost(3), Cost(CAP + 1), Cost(3), Cost(2)
    for s, ctx in zip(code['syms'], code['sctx']):
        cx = sel(ctx)
        if isinstance(s, tuple): S.put('R', cx); pops.put(s[1], cx)
        else: S.put(s, cx)
    it = iter(code['parens'])
    for ctx in code['pctx']:                             # ctx = ('p', deg v, position i, loop length L)
        pc = None if sel is SYM_CTX['none'] else (min(ctx[1], 6), ctx[2] == 0)
        while True:
            t = next(it); Pp.put(t, pc)
            if t == '|': break
    for b in code['cells']: Ce.put(b)
    return S.bits + pops.bits + Pp.bits + Ce.bits + 2 * math.log2(code['root_deg'])


def paper_best(faces, r, v0):
    code = encode(faces, r, v0)
    res = {k: paper_bits(code, f) for k, f in SYM_CTX.items()}
    k = min(res, key=res.get)
    return res[k], k


if __name__ == '__main__':
    from tct_viz import uniform_graph, hull_graph, stacked_graph
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
    seeds = [int(x) for x in sys.argv[2:]] or [1, 2]
    fams = [('uniform random', lambda s: uniform_graph(n, s)), ('hull (Delaunay-like)', lambda s: hull_graph(n, s)[0]),
            ('stacked', lambda s: stacked_graph(n, s))]
    print(f'bits per vertex, {n} vertices, mean over seeds {seeds}')
    print(f'{"family":22s} {"paper (estimate)":>17s} {"tree form (actual)":>19s} {"change":>7s}   paper context used')
    for name, mk in fams:
        p = t = 0.0; used = Counter()
        for s in seeds:
            f = mk(s); r, v0, _ = f[0]
            V = len({v for x in f for v in x})
            pb, k = paper_best(f, r, v0); used[k] += 1
            p += pb / V / len(seeds)
            t += 8 * len(compress(f, r, v0)) / V / len(seeds)
        print(f'{name:22s} {p:17.2f} {t:19.2f} {100 * (t - p) / p:+6.0f}%   {", ".join(used)}', flush=True)
