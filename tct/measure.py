import random, math, sys
from collections import Counter, defaultdict
import numpy as np
from tct import encode, decode
from gen import sphere_hull, flip_mix, stacked, nested_triangles


def gamma(x):           # Elias gamma length for x >= 1
    return 2 * int(math.log2(x)) + 1


def raw_bits(code):
    b = gamma(code['root_deg'])
    for t in code['syms']:
        b += 1 if t == '0' else 2 if t == 'N' else 2 + gamma(t[1] + 1)
    b += sum(1 if t == '|' else 2 for t in code['parens'])
    b += len(code['cells'])
    return b


def adaptive(seq, ctx_len=0):
    """ideal adaptive arithmetic-coding cost (KT estimator), optional context"""
    counts = defaultdict(Counter); alpha = sorted(set(seq), key=str); A = len(alpha)
    bits = 0.0; hist = ()
    for s in seq:
        c = counts[hist]; tot = sum(c.values())
        bits -= math.log2((c[s] + 0.5) / (tot + 0.5 * A))
        c[s] += 1
        if ctx_len: hist = (hist + (s,))[-ctx_len:]
    return bits


def coded_bits(code, ctx=3):
    syms = ['R' if isinstance(t, tuple) else t for t in code['syms']]
    b = gamma(code['root_deg'])
    b += adaptive(syms, ctx)
    b += sum(gamma(t[1] + 1) for t in code['syms'] if isinstance(t, tuple))
    b += adaptive(code['parens'], ctx) if code['parens'] else 0
    b += adaptive(code['cells'], 0) if code['cells'] else 0
    return b


def run(kind, n, reps, seed=0):
    rng = random.Random(seed); nr = np.random.default_rng(seed)
    out = []
    for _ in range(reps):
        f = sphere_hull(n, nr)
        if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
        if kind == 'stacked': f = stacked(n, rng)
        a, b, _ = rng.choice(f)
        code = encode(f, a, b)
        st = code['stats']
        out.append(dict(raw=raw_bits(code) / n, coded=coded_bits(code) / n,
                        syms=len(code['syms']) / n, parens=len(code['parens']) / n,
                        cells=len(code['cells']) / n, Z=st['Z'] / n, Y=st['ychords'] / n,
                        tcs=st['tc'] / n, term=st['terminal'] / n,
                        depth=max(code['depth'].values())))
    return {k: float(np.mean([o[k] for o in out])) for k in out[0]}


if __name__ == '__main__':
    for kind in ('uniform', 'hull', 'stacked'):
        for n in (200, 1000, 3000):
            r = run(kind, n, 3 if n < 3000 else 1)
            print(kind, n, ' '.join(f"{k}={v:.3f}" for k, v in r.items()), flush=True)
