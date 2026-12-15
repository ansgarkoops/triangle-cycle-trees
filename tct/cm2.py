"""Shared probability machinery for TCT (lazy2) and Edgebreaker (eb2).

Engine(mode):
  mode='kt' : one adaptive Krichevsky-Trofimov estimator per (kind, ctxs[0])   -- exactly measure2.KT(2)
  mode='cm' : logistic mixing (PAQ style) of the count-based estimators of ALL contexts in ctxs;
              the mixing weight of every input is selected by (kind, input index, confidence
              bucket of that input) and trained online; the mixed probability is then averaged
              with an adaptive probability map (APM / SSE) of itself.
Every decision is binary.  Engine.bit(kind, ctxs, y) returns y and accumulates the ideal
arithmetic-coding cost -log2 p(y).  If a real arithmetic coder is attached (ArithEncoder /
ArithDecoder) the same probabilities drive it; with a decoder attached y is None on input and
the decoded bit is returned -- so encoder and decoder run literally the same model code.
"""
import math
from collections import defaultdict

LN2 = math.log(2.0)
PMIN = 1.0 / 4096           # probabilities are clamped to [PMIN, 1-PMIN] in cm mode


class Engine:
    def __init__(self, mode='cm', coder=None, lr=0.01, limit=1000, prior=0.5, sse=True, w0=0.3, wx=0.3, log=False):
        self.mode = mode; self.coder = coder
        self.tab = {}                    # (kind, i, ctx) -> [n0, n1]
        self.w = {}                      # mixer weights
        self.apm = {}
        self.bits = defaultdict(float)
        self.count = defaultdict(int)
        self.lr = lr; self.limit = limit; self.prior = prior; self.sse = sse; self.w0 = w0; self.wx = wx
        self.log = [] if log else None   # optional trace of (kind, ctxs) -- decoder reproducibility

    def total(self): return sum(self.bits.values())

    def bit(self, kind, ctxs, y=None, ext=None):
        """ext: optional tuple of probabilities from external (parametric) predictors; in cm mode
        each is one more mixer input (ignored in kt mode)"""
        if self.log is not None: self.log.append((kind, ctxs, ext))
        tab = self.tab
        if self.mode == 'kt':
            key = (kind, ctxs[0]); c = tab.get(key)
            if c is None: c = tab[key] = [0, 0]
            p1 = (c[1] + 0.5) / (c[0] + c[1] + 1.0)
            y = self._io(y, p1)
            self.bits[kind] -= math.log(p1 if y else 1.0 - p1) / LN2; self.count[kind] += 1
            c[y] += 1
            return y
        pr = self.prior; slots = []; st = []; ws = []; W = self.w
        i = 0; dot = 0.0
        for cx in ctxs:
            key = (kind, i, cx); c = tab.get(key)
            if c is None: c = tab[key] = [0, 0]
            slots.append(c)
            n0, n1 = c; n = n0 + n1
            s = math.log((n1 + pr) / (n0 + pr)); st.append(s)
            # the weight of an input is selected by that input's own confidence (count bucket)
            wk = (kind, i, 0 if n < 1 else 1 if n < 3 else 2 if n < 8 else 3 if n < 24 else 4 if n < 80 else 5)
            w = W.get(wk)
            if w is None: w = W[wk] = [self.w0 if len(ctxs) > 1 else 1.0]
            ws.append(w); dot += w[0] * s
            i += 1
        if ext is not None:
            for q in ext:
                if q < 1e-4: q = 1e-4
                elif q > 1.0 - 1e-4: q = 1.0 - 1e-4
                s = math.log(q / (1.0 - q)); st.append(s)
                wk = (kind, i, 9)
                w = W.get(wk)
                if w is None: w = W[wk] = [self.wx]
                ws.append(w); dot += w[0] * s
                i += 1
        if dot > 12.0: dot = 12.0
        elif dot < -12.0: dot = -12.0
        pm = 1.0 / (1.0 + math.exp(-dot))
        p1 = pm
        if self.sse:                    # APM: interpolated table over stretch(pm), per kind
            a = self.apm.get(kind)
            if a is None:
                a = self.apm[kind] = [1.0 / (1.0 + math.exp(-(j - 12) * 0.5)) for j in range(25)]
            pos = (dot + 6.0) * 2.0
            if pos < 0.0: pos = 0.0
            elif pos > 23.999: pos = 23.999
            j = int(pos); fr = pos - j
            pa = a[j] * (1.0 - fr) + a[j + 1] * fr
            p1 = 0.5 * (pm + pa)
        if p1 < PMIN: p1 = PMIN
        elif p1 > 1.0 - PMIN: p1 = 1.0 - PMIN
        y = self._io(y, p1)
        self.bits[kind] -= math.log(p1 if y else 1.0 - p1) / LN2; self.count[kind] += 1
        # updates
        err = (y - pm) * self.lr
        for w, s in zip(ws, st): w[0] += err * s
        if self.sse:
            a[j] += (y - a[j]) * 0.02 * (1.0 - fr); a[j + 1] += (y - a[j + 1]) * 0.02 * fr
        lim = self.limit
        for c in slots:
            c[y] += 1
            if c[0] + c[1] > lim: c[0] *= 0.5; c[1] *= 0.5
        return y

    def _io(self, y, p1):
        cd = self.coder
        if cd is None: return y
        p16 = int(p1 * 65536.0)
        if p16 < 1: p16 = 1
        elif p16 > 65535: p16 = 65535
        if y is None: return cd.decode(p16)
        cd.encode(y, p16); return y

    # ---- integer helpers shared by all coders
    def gamma(self, kind, x, y=None):
        """Elias-gamma style integer >= 1 with flat (p = 1/2) bits; returns the integer"""
        if x is not None:
            nb = x.bit_length() - 1
            for _ in range(nb): self.flat(kind, 0)
            self.flat(kind, 1)
            for i in range(nb - 1, -1, -1): self.flat(kind, (x >> i) & 1)
            return x
        nb = 0
        while self.flat(kind, None) == 0: nb += 1
        x = 1
        for _ in range(nb): x = (x << 1) | self.flat(kind, None)
        return x

    def flat(self, kind, y):
        cd = self.coder
        if cd is not None:
            if y is None: y = cd.decode(32768)
            else: cd.encode(y, 32768)
        self.bits[kind] += 1.0; self.count[kind] += 1
        return y


TOP = 48; MASK = (1 << 56) - 1          # 56-bit carry-less binary arithmetic coder (lpaq style)


class ArithEncoder:
    """p16 = P(bit = 1) * 65536"""
    def __init__(self): self.x1 = 0; self.x2 = MASK; self.out = bytearray()
    def encode(self, y, p16):
        xmid = self.x1 + ((self.x2 - self.x1) >> 16) * p16
        if y: self.x2 = xmid
        else: self.x1 = xmid + 1
        while (self.x1 ^ self.x2) >> TOP == 0:
            self.out.append(self.x2 >> TOP)
            self.x1 = (self.x1 << 8) & MASK
            self.x2 = ((self.x2 << 8) & MASK) | 255
    def finish(self):
        self.out.append(self.x1 >> TOP); self.out.append(((self.x1 >> (TOP - 8)) & 255) + 1 if ((self.x1 >> (TOP - 8)) & 255) < 255 else 255)
        return bytes(self.out)


class ArithDecoder:
    def __init__(self, data):
        self.data = data; self.pos = 0; self.x1 = 0; self.x2 = MASK; self.x = 0
        for _ in range(7): self.x = (self.x << 8) | self._byte()
    def _byte(self):
        b = self.data[self.pos] if self.pos < len(self.data) else 255
        self.pos += 1; return b
    def decode(self, p16):
        xmid = self.x1 + ((self.x2 - self.x1) >> 16) * p16
        if self.x <= xmid: y = 1; self.x2 = xmid
        else: y = 0; self.x1 = xmid + 1
        while (self.x1 ^ self.x2) >> TOP == 0:
            self.x1 = (self.x1 << 8) & MASK
            self.x2 = ((self.x2 << 8) & MASK) | 255
            self.x = ((self.x << 8) & MASK) | self._byte()
        return y


class OnlineLR:
    """Online logistic regression (Adagrad) on a numeric feature vector: a generic parametric
    predictor whose output probability can be passed to Engine.bit(..., ext=(p,))."""
    def __init__(self, lr=0.1): self.w = {}; self.lr = lr
    def predict(self, kind, x):
        st = self.w.get(kind)
        if st is None: st = self.w[kind] = ([0.0] * len(x), [1e-3] * len(x))
        self.cur = (st, x)
        z = 0.0
        for a, b in zip(st[0], x): z += a * b
        if z > 12.0: z = 12.0
        elif z < -12.0: z = -12.0
        self.p = 1.0 / (1.0 + math.exp(-z))
        return self.p
    def update(self, y):
        (w, G), x = self.cur; e = y - self.p; lr = self.lr
        for i, b in enumerate(x):
            g = e * b
            if g != 0.0:
                G[i] += g * g; w[i] += lr * g / math.sqrt(G[i])
