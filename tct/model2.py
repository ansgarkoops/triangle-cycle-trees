"""Binarisation + contexts of the lazy2 symbols ("peeling" design).

Every face of the code is one peeling step of an unexplored polygon: the face on the current
edge has either a NEW third vertex or a third vertex ON the polygon, which is then located.
Three kinds of binary decisions are shared by region starts and ring steps:
   'N?'   new vertex?            (region start: symbol I;   ring: symbol N)
   'side' lining side or path side?   (ring only; forced when one side has no candidate)
   'loc'  unary location on that side: "is it the next candidate?"  (T offset, L distance, P rank)
Every decision is made through Model.dec(kind, F, y): F is a tuple of raw decoder-state
features and the context specification (spec_tct.SPEC if present, else DEFAULT_SPEC) turns it
into the tuple of contexts handed to cm2.Engine (ctxs[0] is the single context of KT mode).
The same object encodes (symbol given) and decodes (symbol None).

Features (all decoder-known when the decision is coded):
  st     0 ring step, 1 region start             o     origin of the region (0 Z-loop child,
  per    perimeter of the unexplored polygon           1 cut off by L(d>=2), 2/3 the two parts of a T)
         (ring: rem + plen + 1, start: k)        k     lining length of the region
  rem    lining candidates (ring: k - pi, start: k - 2)       b   admissible path candidates
  a      path vertices already adjacent to p (start: 1)       plen = a + b (start: 1)
  dp,dc  known degrees of the two ends of the peeled edge (ring: p, c; start: P1, P0)
  gp,gc  their open sectors (degree - faces)     ones  interior steps at p      zc  lining steps at c
  h1,h2  previous two step types (6 = region start)    dn,dq degree of nearest lining / path candidate
  kids   Z-loops sealed so far in this TC        dep   depth of the TC          steps  ring steps so far
 loc:
  sd     0 lining side, 1 path side, 2 region start
  e      size (minus 1) of the polygon cut off if the answer is yes (lining/start: j, path: a - 1 + j)
  j      unary position on the side, m = candidates left after this one, far = candidates on the other side
  per2   perimeter that remains if the answer is yes
  dj,gj  degree / open sectors of the candidate vertex
"""
from cm2 import Engine
from ctxspec import compile_spec
from tied2 import Tied

NAMES = {'N?': 'st per a rem b plen dp dc ones zc h1 h2 dn dq k gp gc kids o dep steps'.split(),
         'loc': 'sd e j m far per2 dj gj dp dc a k h1 ones zc o'.split()}
NAMES['side'] = NAMES['N?']
CAT = ('o', 'h1', 'h2', 'st', 'sd')

DEFAULT_SPEC = {
    'N?': [[('a', 'l4'), ('dp', 'c6'), ('per', 'l4'), ('zc', 'c1')], [('per', 'lgf'), ('a', 'c3')],
           [('dp', 'c9'), ('dc', 'c6'), ('ones', 'c2'), ('st', 'id')], [('dc', 'c6'), ('h1', 'id'), ('b', 'c2')],
           [('rem', 'c3'), ('b', 'c3'), ('a', 'c3'), ('h1', 'id')], [('h1', 'id'), ('h2', 'id'), ('ones', 'c3'), ('zc', 'c3')],
           [('k', 'c6'), ('o', 'id'), ('dp', 'c9'), ('st', 'id')]],
    'side': [[('dc', 'c6'), ('b', 'c3'), ('rem', 'c3'), ('a', 'c3')], [('dp', 'c9'), ('h1', 'id')],
             [('dc', 'c6'), ('h1', 'id'), ('b', 'c2')], [('rem', 'c6'), ('b', 'c6')],
             [('h1', 'id'), ('h2', 'id'), ('ones', 'c3'), ('zc', 'c3')]],
    'loc': [[('e', 'c6'), ('m', 'c4'), ('sd', 'id')], [('e', 'c6'), ('m', 'c4'), ('far', 'c3')], [('j', 'c3'), ('dj', 'c9'), ('m', 'c2'), ('sd', 'id')],
            [('e', 'c6'), ('per2', 'lgf')], [('j', 'c2'), ('h1', 'id'), ('dc', 'c6'), ('sd', 'id')], [('j', 'c2'), ('dp', 'c9'), ('dj', 'c9'), ('sd', 'id')]],
}


def load_spec():
    try:
        from spec_tct import SPEC
        return SPEC
    except ImportError:
        return DEFAULT_SPEC


class Model:
    def __init__(self, engine=None, spec=None, tied=True, **kw):
        self.E = engine if engine is not None else Engine(**kw)
        self.T = Tied() if (tied and self.E.mode == 'cm') else None      # product-form location predictor
        spec = spec if spec is not None else load_spec()
        self.ctx = {k: compile_spec(spec[k], NAMES[k]) for k in NAMES}

    def bits(self): return self.E.total()

    def dec(self, kind, F, y, ext=None):
        return self.E.bit(kind, self.ctx[kind](F), y, ext)

    # ---------------------------------------------------------------- root
    def root(self, d):
        return self.E.gamma('root', d)

    # ---------------------------------------------------------------- region start
    def start(self, S, sym):
        k = S.k; P = S.P; deg = S.deg; fc = S.fc; o = S.origin
        p0 = P[0]; p1 = P[1]; d0 = deg[p0]; d1 = deg[p1]
        F = (1, k, 1, k - 2, 0, 1, d1, d0, 0, 0, 6, 6, deg[P[2]], deg[P[k - 1]], k, d1 - fc[p1], d0 - fc[p0], 0, o, S.dep, 0)
        if self.dec('N?', F, None if sym is None else int(sym == 'I')): return 'I'
        L = k - 2                                   # candidates m = 2 .. k-1  <->  j = 1 .. L
        m = None if sym is None else sym[1]
        T = self.T
        if T: T.prepare(k, [(1, L)])
        for j in range(1, L):
            v = P[j + 1]
            F = (2, j, j, L - j, 0, k - j, deg[v], deg[v] - fc[v], d1, d0, 1, k, 6, 0, 0, o)
            if self.dec('loc', F, None if m is None else int(m == j + 1), (T.hazard(0, j),) if T else None):
                if T: T.update(j)
                return ('T', j + 1)
            if T: T.skip(0, j)
        if T: T.update(L)
        return ('T', L + 1)

    # ---------------------------------------------------------------- ring step
    def peel(self, S, sym):
        deg = S.deg; fc = S.fc; P = S.P; k = S.k; path = S.path
        rem = S.rem; b = S.b; plen = len(path); ones = S.ones; p = S.p; c = S.c
        dp = deg[p]; dc = deg[c]; h1 = S.h1; a = plen - b; per = rem + plen + 1; o = S.origin
        t = None if sym is None else sym[0]
        if rem == 0 and b == 0:
            assert t in (None, 'N'); return ('N',)          # forced
        F = (0, per, a, rem, b, plen, dp, dc, ones, S.zc, h1, S.h2,
             deg[P[(S.pi + 1) % k]] if rem else 0, deg[path[b - 1]] if b else 0,
             k, dp - fc[p], dc - fc[c], S.kids, o, S.dep, S.steps)
        if self.dec('N?', F, None if t is None else int(t == 'N')): return ('N',)
        T = self.T
        if T: T.prepare(per, [(1, rem), (a, a + b - 1)])
        if rem == 0: assert t in (None, 'P'); side = 0      # forced
        elif b == 0: assert t in (None, 'L'); side = 1      # forced
        else: side = self.dec('side', F, None if t is None else int(t == 'L'), (T.p_side0(),) if T else None)
        if side:
            d = None if t is None else sym[1]
            pi = S.pi
            for j in range(1, rem):
                v = P[(pi + j) % k]
                F = (0, j, j, rem - j, b, per - j, deg[v], deg[v] - fc[v], dp, dc, a, k, h1, ones, S.zc, o)
                if self.dec('loc', F, None if d is None else int(d == j), (T.hazard(0, j),) if T else None):
                    if T: T.update(j)
                    return ('L', j)
                if T: T.skip(0, j)
            if T: T.update(rem)
            return ('L', rem)
        q = None if t is None else sym[1]
        for j in range(1, b):
            v = path[b - j]; e = a - 1 + j
            F = (1, e, j, b - j, rem, per - e, deg[v], deg[v] - fc[v], dp, dc, a, k, h1, ones, S.zc, o)
            if self.dec('loc', F, None if q is None else int(q == j), (T.hazard(1, e),) if T else None):
                if T: T.update(e)
                return ('P', j)
            if T: T.skip(1, e)
        if T: T.update(a - 1 + b)
        return ('P', b)


class Recorder(Model):
    """records (F, bit) per kind instead of coding (offline context search)"""
    def __init__(self): self.rec = {}; self.E = None; self.T = None
    def root(self, d): return d
    def dec(self, kind, F, y, ext=None):
        self.rec.setdefault(kind, []).append((F, y)); return y
