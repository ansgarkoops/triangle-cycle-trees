"""Coded size with the decoder-reproducible context model."""
import random, math
from collections import Counter, defaultdict
import numpy as np
from tct import encode
from gen import sphere_hull, flip_mix, stacked
from measure import gamma, adaptive, raw_bits


class KT:
    def __init__(self, A): self.c = defaultdict(Counter); self.A = A; self.bits = 0.0
    def code(self, ctx, s):
        c = self.c[ctx]; tot = sum(c.values())
        self.bits -= math.log2((c[s] + 0.5) / (tot + 0.5 * self.A)); c[s] += 1


def ctx_bits(code, use_ctx=True):
    out = {}
    m = KT(3 + 9)                       # '0','N', R1..R9(+escape)
    esc = 0.0
    for t, cx in zip(code['syms'], code['sctx']):
        cx = cx if use_ctx else ()
        if isinstance(t, tuple):
            s = 'R%d' % min(t[1], 9)
            if t[1] >= 9: esc += gamma(t[1] - 8)
        else: s = t
        m.code(cx, s)
    out['syms'] = m.bits + esc
    # parens: tokens per loop vertex, context = (vertex ctx, previous token in vertex)
    p = KT(3); it = iter(code['parens'])
    for cx in code['pctx']:
        prev = None
        while True:
            t = next(it); p.code((cx if use_ctx else (), prev), t); prev = t
            if t == '|': break
    out['parens'] = p.bits
    out['cells'] = adaptive(code['cells']) if code['cells'] else 0.0
    out['root'] = gamma(code['root_deg'])
    out['total'] = sum(out.values())
    return out


if __name__ == '__main__':
    for kind in ('uniform', 'hull', 'stacked'):
        for n in (1000, 5000):
            rng = random.Random(n); nr = np.random.default_rng(n)
            f = sphere_hull(n, nr)
            if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
            if kind == 'stacked': f = stacked(n, rng)
            code = encode(f, *rng.choice(f)[:2])
            a = ctx_bits(code, True); b = ctx_bits(code, False)
            print(kind, n, 'raw %.3f' % (raw_bits(code) / n),
                  'nocontext %.3f' % (b['total'] / n),
                  'context %.3f' % (a['total'] / n),
                  ' [' + ' '.join('%s=%.3f' % (k, v / n) for k, v in a.items() if k != 'total') + ']', flush=True)
