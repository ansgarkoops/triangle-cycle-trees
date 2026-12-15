"""Models for tct3d.run: a real prefix-code bitstream and an adaptive KT estimate on decoder-known contexts."""
import math
from collections import defaultdict


def gamma_bits(x):                       # Elias gamma, x >= 1
    n = x.bit_length() - 1
    return '0' * n + bin(x)[2:]


class BitReader:
    def __init__(self, s): self.s = s; self.i = 0
    def bit(self):
        c = self.s[self.i]; self.i += 1; return c
    def gamma(self):
        n = 0
        while self.bit() == '0': n += 1
        x = 1
        for _ in range(n): x = 2 * x + (self.bit() == '1')
        return x


# ---- decoder-known contexts of the "new vertex?" decision (chosen on tuning meshes, tune3.py) ----------
def ctxN_tct(S):
    """best candidate (open faces, existing edges, closing edges), tetrahedra so far around the two gate
    edges at the pivot, tetrahedra so far at the pivot, previous symbol.  No level feature: adding the
    levels of the gate vertices made the estimate worse on 3 of 4 tuning families (tune3.py, c1 vs c0)."""
    return (S.fR[0][:3] if S.nR else None, S.val[0], min(S.val[1], 4), min(S.ntet[S.p], 31) // 4, S.prev == 'N')


ctxN_flat = ctxN_tct


def ctxN_cb(S):                          # cut-border baselines (best of three variants in tune3.py)
    return (S.fR[0][:3] if S.nR else None, S.fE[0][:2] if S.nE else None, S.val[0], min(S.val[1], 4), min(S.vab, 4))


CTX = dict(tct=ctxN_tct, flat=ctxN_flat, fifo=ctxN_cb, lifo=ctxN_cb, prio=ctxN_cb)
KINDS = ('N', 'R', 'E', 'G', 'A')


class Coder:
    """enc: receives the true symbol and writes prefix-code bits; dec: reads the symbol from the bits.
       Both sides accumulate the adaptive (KT) code length and a context trace; the two must agree.

       prefix code : kind in unary over the available kinds (N, R, E, G, A; R / E omitted when their
                     candidate list is empty), then Elias gamma of the index (nothing if one candidate).
       KT estimate : binary decisions, each with its own KT estimator per context:
                     'N?'; then "is it this candidate?" along the R list, then along the first 6 of the E
                     list (context = features of the candidate); then rest-of-E / G / A with a bucketed index."""
    def __init__(self, bits=None, ctxfn=ctxN_tct, use_ctx=True):
        self.dec = bits is not None
        self.rd = BitReader(bits) if self.dec else None
        self.w = []; self.ctxfn = ctxfn; self.use_ctx = use_ctx
        self.cnt = defaultdict(lambda: defaultdict(int)); self.tot = defaultdict(int)
        self.kt = defaultdict(float); self.trace = []; self.nsym = 0; self.pbits = 0

    def _kt(self, part, ctx, s, A=2):
        self.trace.append((part, ctx))
        c = self.cnt[(part, ctx)]; t = self.tot[(part, ctx)]
        self.kt[part] -= math.log2((c[s] + 0.5) / (t + 0.5 * A)); c[s] += 1; self.tot[(part, ctx)] = t + 1

    def step(self, S, sym):
        nR = S.nR; nE = S.nE; self.nsym += 1
        kinds = [k for k in KINDS if not (k == 'R' and not nR) and not (k == 'E' and not nE)]
        # ---------- prefix code
        if self.dec:
            r = self.rd; i = 0
            while i < len(kinds) - 1 and r.bit() == '1': i += 1
            t = kinds[i]
            if t == 'N': sym = ('N',)
            elif t == 'R': sym = ('R', r.gamma() - 1 if nR > 1 else 0)
            elif t == 'E': sym = ('E', r.gamma() - 1 if nE > 1 else 0)
            else: sym = (t, r.gamma() - 1)
        else:
            t = sym[0]; i = kinds.index(t)
            b = '1' * i + ('0' if i < len(kinds) - 1 else '')
            if t == 'R': b += gamma_bits(sym[1] + 1) if nR > 1 else ''
            elif t == 'E': b += gamma_bits(sym[1] + 1) if nE > 1 else ''
            elif t != 'N': b += gamma_bits(sym[1] + 1)
            self.w.append(b); self.pbits += len(b)
        # ---------- adaptive estimate (identical computation on both sides)
        u = self.use_ctx
        self._kt('N?', self.ctxfn(S) if u else (nR > 0, nE > 0), t == 'N')
        if t == 'N': return sym
        hit = sym[1] if t == 'R' else -1
        for i in range(nR if hit < 0 else hit + 1):
            self._kt('R', (S.fR[i], min(i, 3), min(nR - i, 3)) if u else (min(i, 3),), i == hit)
        if hit >= 0: return sym
        hit = sym[1] if t == 'E' and sym[1] < 6 else -1
        for i in range(min(nE, 6) if hit < 0 else hit + 1):
            self._kt('E', (S.fE[i][:4], min(i, 5)) if u else (min(i, 5),), i == hit)
        if hit >= 0: return sym
        self._kt('far', (nE > 6,), t, 3)
        if t == 'A': self.kt['far'] += math.log2(S.nv)
        else:
            j = sym[1] - 6 if t == 'E' else sym[1]
            bk = (j + 1).bit_length() - 1
            self._kt('far', (t,), min(bk, 15), 16); self.kt['far'] += bk
        return sym

    def bits(self): return ''.join(self.w)
    def kt_total(self): return sum(self.kt.values())
