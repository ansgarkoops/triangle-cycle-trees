"""Fixed-probability pricing of the offset-free coder (a static arithmetic code: cost =
-log2 of a FIXED probability, renormalised over the options the decoder knows are possible)."""
import math
from lazy3 import encode3

W0 = dict(N=0.5, L=0.2, P=0.15, J=0.08, Jh=0.03, Lc=0.04, I=0.6, T=0.3, E=0.1, rho=0.3)

def cost(log, W):
    bits = 0.0
    for e in log:
        if e[0] == 'root': bits += 2 * int(math.log2(e[1])) + 1; continue
        opts, sym = e[1], e[-1]
        tot = sum(W[o] for o in opts)
        bits -= math.log2(W[sym[0]] / tot)
        if sym[0] == 'P':
            b, q, rho = e[2], sym[1], W['rho']
            if b > 1: bits -= math.log2((1 - rho) * rho ** (q - 1) / (1 - rho ** b))
    return bits

def price3(faces, r, v0, W=W0): return cost(encode3(faces, r, v0)['log'], W)
