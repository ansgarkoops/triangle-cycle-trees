import random, math, numpy as np
from tct import encode
from gen import sphere_hull, flip_mix, stacked
from measure2 import KT
def ybits(code, ctxf):
    p = KT(2); it = iter(code['parens']); stack = []
    for (_, dv, i, L) in code['pctx']:
        t = next(it)
        while stack and stack[-1] != i - 1:
            if i != L - 1: p.code(('c',) + ctxf(dv, i, L, stack, 0), t == ')')
            if t != ')': break
            stack.pop(); t = next(it)
        opened = 0
        while i <= L - 3:
            p.code(('o',) + ctxf(dv, i, L, stack, opened), t == '(')
            if t != '(': break
            stack.append(i); opened += 1; t = next(it)
    return p.bits
V = {
 'base': lambda dv,i,L,st,o: (dv, min(len(st),2), min(i-st[-1],4) if st else 0, min(o,2)),
 '+L':   lambda dv,i,L,st,o: (dv, min(len(st),2), min(i-st[-1],4) if st else 0, min(o,2), min(L,7)),
 '+rem': lambda dv,i,L,st,o: (dv, min(len(st),2), min(i-st[-1],4) if st else 0, min(o,2), min(L-1-i,4)),
 'deg-only': lambda dv,i,L,st,o: (dv, min(o,2)),
}
for kind in ('uniform','hull','stacked'):
    n=10000; rng=random.Random(n); nr=np.random.default_rng(n)
    f=sphere_hull(n,nr)
    if kind=='uniform': f=flip_mix(f,60*n,rng)
    if kind=='stacked': f=stacked(n,rng)
    code=encode(f,*rng.choice(f)[:2])
    print(kind, {k: round(ybits(code,fn)/n,3) for k,fn in V.items()}, flush=True)
