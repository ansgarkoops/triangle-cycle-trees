"""Final coder: forced decisions are skipped, contexts are decoder state only."""
import random, math, sys
from collections import Counter, defaultdict
import numpy as np
from tct import encode
from gen import sphere_hull, flip_mix, stacked
from measure import gamma, adaptive, raw_bits
from measure2 import KT

def final_bits(code):
    z = KT(2); nr = KT(2); pop = KT(2); hist = ()
    for t, (_, dp, ones, dc, atp0, plen) in zip(code['syms'], code['sctx']):
        is0 = t == '0'
        if atp0: assert not is0
        else: z.code((dp, hist[-1:]), is0)          # after the k-th zero only 1s remain
        if not is0:
            isR = isinstance(t, tuple)
            if plen < 2: assert not isR
            if plen >= 2: nr.code((dc, min(plen, 4), atp0), isR)   # R needs an earlier occurrence
            if isR: assert 1 <= t[1] <= plen - 1
            if isR:                                        # pops in 1..plen-1, unary with adaptive bits
                for j in range(1, plen - 1):
                    stop = t[1] == j; pop.code((min(j, 4),), stop)
                    if stop: break
        hist = (hist + ('R' if isinstance(t, tuple) else t,))[-3:]
    syms = z.bits + nr.bits + pop.bits
    # opens/closes are re-coded exactly below with the same legality rules
    p = KT(2); it = iter(code['parens']); stack = []
    for (_, dv, i, L) in code['pctx']:
        t = next(it)
        while True:                               # closes
            if not (stack and stack[-1] != i - 1): break
            if i == L - 1: assert t == ')'
            if i != L - 1: p.code(('c', dv, min(len(stack), 2), min(i - stack[-1], 4), min(L, 7)), t == ')')
            if t != ')': break
            stack.pop(); t = next(it)
        opened = 0
        while True:                               # opens
            if i > L - 3: assert t != '('; break
            p.code(('o', dv, min(opened, 2), min(len(stack), 2), min(L, 7)), t == '(')
            if t != '(': break
            stack.append(i); opened += 1; t = next(it)
        assert t == '|'
    assert not stack and next(it, None) is None
    cells = adaptive(code['cells']) if code['cells'] else 0.0
    return syms, p.bits, cells


def flag_bits(code):
    """presence bits, context = edge kind (inner chord vs same-layer), decoder-known"""
    m = KT(2); d = code['depth']
    for e, b in zip(code['edge_order'], code['flags']):
        a, c = tuple(e); m.code((d[a] == d[c],), b)
    return m.bits

if __name__ == '__main__':
    for kind in ('uniform', 'hull', 'stacked'):
        n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
        rng = random.Random(n); nr_ = np.random.default_rng(n)
        f = sphere_hull(n, nr_)
        if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
        if kind == 'stacked': f = stacked(n, rng)
        code = encode(f, *rng.choice(f)[:2])
        s, p, c = final_bits(code)
        print(kind, n, 'raw %.3f' % (raw_bits(code) / n), 'coded %.3f' % ((s + p + c) / n), '[syms %.3f Y %.3f cells %.3f]' % (s / n, p / n, c / n), flush=True)
