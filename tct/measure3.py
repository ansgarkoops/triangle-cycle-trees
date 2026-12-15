"""Binarised context coding (decoder-reproducible contexts)."""
import random, math
from collections import Counter, defaultdict
import numpy as np
from tct import encode
from gen import sphere_hull, flip_mix, stacked
from measure import gamma, adaptive, raw_bits
from measure2 import KT

def bin_bits(code, variant):
    zero = KT(2); nr = KT(2); pop = KT(10); esc = 0.0
    hist = ()
    for t, (_, dp, ones, dc) in zip(code['syms'], code['sctx']):
        cz = {'none': (), 'hist': hist, 'deg': (dp,), 'deg+hist': (dp, hist[-1:] )}[variant]
        is0 = t == '0'; zero.code(cz, is0)
        if not is0:
            isR = isinstance(t, tuple); nr.code((dc,) if variant != 'none' else (), isR)
            if isR:
                pop.code((), min(t[1], 9))
                if t[1] >= 9: esc += gamma(t[1] - 8)
        s = 'R' if isinstance(t, tuple) else t
        hist = (hist + (s,))[-3:]
    syms = zero.bits + nr.bits + pop.bits + esc
    # parens binarised: at each vertex: closes count then opens count, unary with contexts
    p = KT(2); it = iter(code['parens'])
    for (_, dv) in code['pctx']:
        prev = None; j = 0
        while True:
            t = next(it)
            ctx = ((dv if variant != 'none' else 0), prev, min(j, 2))
            if prev in (None, ')'):
                p.code(ctx + ('c',), t == ')')
                if t == ')': prev = t; j += 1; continue
            p.code(ctx + ('o',), t == '(')
            if t == '(': prev = t; j += 1; continue
            break
    cells = adaptive(code['cells']) if code['cells'] else 0.0
    return syms, p.bits, cells

if __name__ == '__main__':
    for kind in ('uniform', 'hull', 'stacked'):
        n = 10000
        rng = random.Random(n); nr_ = np.random.default_rng(n)
        f = sphere_hull(n, nr_)
        if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
        if kind == 'stacked': f = stacked(n, rng)
        code = encode(f, *rng.choice(f)[:2])
        for v in ('none', 'hist', 'deg', 'deg+hist'):
            s, p, c = bin_bits(code, v)
            print(kind, n, v, 'total %.3f' % ((s + p + c) / n), 'syms %.3f parens %.3f cells %.3f' % (s / n, p / n, c / n), flush=True)
