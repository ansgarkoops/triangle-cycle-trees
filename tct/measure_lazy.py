import random, sys, numpy as np
from lazy import encode_lazy
from tct import encode
from gen import sphere_hull, flip_mix, stacked
from measure2 import KT
from measure4 import final_bits

def unary(model, ctx, val, limit):
    """val in 0..limit, unary with adaptive stop bits; the last stop is implied"""
    for j in range(limit):
        stop = val == j; model.code(ctx + (min(j, 4),), stop)
        if stop: return

def lazy_total(code):
    st, so, lin, jmp, nr, pop, off = KT(2), KT(2), KT(2), KT(2), KT(2), KT(2), KT(2)
    hist = (); bits = {}
    for t, cx in zip(code['syms'], code['sctx']):
        if cx[0] == 'start':
            kk = cx[1]
            st.code((kk,), t == 'I')
            if t != 'I': unary(so, ('m', kk), t[1] - 2, code_k(t, cx))
            continue
        _, dp, ones, dc, atp0, plen, rem = cx
        is_lin = t == '0' or (isinstance(t, tuple) and t[0] == 'J')
        if not atp0: lin.code((dp, hist[-1:]), is_lin)
        if is_lin:
            if rem >= 2:
                isJ = t != '0'; jmp.code((dp, min(rem, 5)), isJ)
                if isJ: unary(off, ('d',), t[1] - 2, rem - 2)
        else:
            isR = isinstance(t, tuple)
            if plen >= 2: nr.code((dc, min(plen, 4), atp0), isR)
            if isR: unary(pop, ('p',), t[1] - 1, plen - 2)
        hist = (hist + ('L' if is_lin else 'R' if isinstance(t, tuple) else 'N',))[-3:]
    return {'start': st.bits + so.bits, 'lining/interior': lin.bits, 'chord jumps': jmp.bits + off.bits,
            'N/R': nr.bits, 'pops': pop.bits}

def code_k(t, cx): return cx[2] - 3

if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    for kind in ('uniform', 'hull', 'stacked'):
        rng = random.Random(n); nr_ = np.random.default_rng(n)
        f = sphere_hull(n, nr_)
        if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
        if kind == 'stacked': f = stacked(n, rng)
        r, v0, _ = rng.choice(f)
        old = sum(final_bits(encode(f, r, v0))) / n
        c = encode_lazy(f, r, v0); parts = lazy_total(c)
        print(f"{kind:8s} n={n}: eager {old:.3f}  lazy {sum(parts.values())/n:.3f}  [" +
              ' '.join(f'{k}={v/n:.3f}' for k, v in parts.items()) + f"]  J={c['stats']['J']/n:.3f} T={c['stats']['T']/n:.3f}", flush=True)
