"""Edgebreaker baseline with the SAME coding machinery as lazy2 (cm2.Engine).

CLERS is binarised as  C? -> R? -> L? -> E? (else S)  [order = frequency].
Contexts (all computable by a forward decoder from the CLERS prefix alone):
  * the last 1..8 symbols (order-k history),
  * a forward partial decoder (class View) that tracks what a real decoder knows about the
    active boundary: known degrees of the gate vertices and of the vertices next to them,
    the exact loop perimeter when it is known (always on the all-left spine; after an S the
    right loop has unknown length until its E resolves the split offset), the net growth of
    the current loop, the stack depth, and the number of symbols since the last S / E.
python3 eb2.py [n=10000]
"""
import sys, time
from collections import deque
from edgebreaker import clers
from cm2 import Engine
from measure import adaptive


def cap(x, c): return x if x < c else c
def lg(x): return x if x < 6 else 6 if x < 8 else 7 if x < 12 else 8 if x < 20 else 9 if x < 40 else 10


class Node:
    __slots__ = ('deg',)
    def __init__(self, d): self.deg = d


class View:
    """What a forward decoder knows after a CLERS prefix.  Pure function of the prefix.
    Known loop  : the whole boundary as a deque D, D[0] = right gate vertex, D[-1] = left gate vertex.
    Unknown loop: Ls = stack of known vertices left of the gate (top = left gate vertex),
                  Rs = stack of known vertices right of the gate, then (if any) the parent's
                  known deque read through an index ri.  Degrees are those the decoder can count
                  (increments to parent-deque vertices inside an unresolved loop go to an overlay)."""
    def __init__(self):
        self.known = True; self.D = deque(Node(2) for _ in range(3)); self.per = 3
        self.Ls = self.Rs = self.Dref = None; self.ri = 0; self.ov = None; self.alias = None
        self.off = 0; self.stack = []; self.sinceS = 0; self.sinceE = 0

    # --- accessors: i = 0 gate vertex, i = 1 the next one outward
    def left(self, i):
        if self.known: return self.D[-1 - i].deg if len(self.D) > 1 + i else -1
        Ls = self.Ls
        return Ls[-1 - i].deg if len(Ls) > i else -1
    def right(self, i):
        if self.known: return self.D[i].deg if len(self.D) > 1 + i else -1
        Rs = self.Rs
        if len(Rs) > i: return Rs[-1 - i].deg
        if self.Dref is None: return -1
        j = self.ri + i - len(Rs)
        if j >= len(self.Dref) - 1: return -1
        return self.Dref[j].deg + self.ov.get(j, 0)

    def _incL(self):
        if self.known: self.D[-1].deg += 1
        elif self.Ls: self.Ls[-1].deg += 1
    def _incR(self):
        if self.known: self.D[0].deg += 1
        elif self.Rs: self.Rs[-1].deg += 1
        elif self.Dref is not None and self.ri < len(self.Dref) - 1: self.ov[self.ri] = self.ov.get(self.ri, 0) + 1
    def _popR(self):
        if self.known: self.D.popleft()
        elif self.Rs: self.Rs.pop()
        elif self.Dref is not None: self.ri += 1
    def _popL(self):
        if self.known: self.D.pop()
        elif self.Ls: self.Ls.pop()

    def feed(self, s):
        self.sinceS += 1; self.sinceE += 1
        if s == 'C':
            self._incL(); self._incR()
            if self.known: self.D.append(Node(2)); self.per += 1
            else: self.Ls.append(Node(2))
            self.off += 1
        elif s == 'R':
            self._popR(); self._incL(); self._incR(); self.off -= 1
            if self.known: self.per -= 1
        elif s == 'L':
            self._popL(); self._incL(); self._incR(); self.off -= 1
            if self.known: self.per -= 1
        elif s == 'S':
            self._incL(); self._incR(); self.sinceS = 0
            al = Node(2)
            # left loop (resumed after the right loop's E): gate (a, v)
            self.stack.append((self.known, self.D, self.per, self.Ls, self.off, al))
            if self.known: Dref, ri, ov, Rs = self.D, 0, {}, []
            else: Dref, ri, ov, Rs = self.Dref, self.ri, self.ov, self.Rs
            self.known = False; self.D = None; self.per = None
            self.Ls = [al]; self.Rs = Rs; self.Dref = Dref; self.ri = ri; self.ov = ov; self.off = 0
        else:                                           # E
            self.sinceE = 0
            R0 = 3 - self.off                           # initial perimeter of the finished right loop
            if not self.stack: return
            known, D, per, Ls, off, al = self.stack.pop()
            self.known = known
            if known:
                for _ in range(R0 - 1): D.popleft()     # the right loop consumed b, x1 .. x_{R0-2}
                D[0].deg += al.deg                      # the split vertex is resolved (lower bound; eb_cost
                                                        # replaces it by the exact value, see Exact)
                self.D = D; self.per = per + 1 - R0; self.off = off + 1 - R0
                self.Ls = self.Rs = self.Dref = self.ov = None
            else:
                self.D = None; self.per = None; self.Ls = Ls; self.Rs = [al]; self.Dref = None; self.ov = None
                self.off = off + 1 - R0


class Exact:
    """Exact boundary simulation using the split offsets (derivable from the whole string).
    Only used to supply ONE number to the view: the exact degree of a split vertex at the
    moment its right loop is finished -- a real decoder knows it then (the sub-mesh is complete)."""
    def __init__(self, s):
        self.R0 = []; st = []; off = 0; idx = {}
        for i, x in enumerate(s):                       # initial perimeter of every right loop
            if x == 'C': off += 1
            elif x in 'RL': off -= 1
            elif x == 'S': st.append((i, off)); off = 0
            else:
                r0 = 3 - off
                if st: i0, o0 = st.pop(); idx[i0] = r0; off = o0 + 1 - r0
        self.idx = idx; self.D = deque(Node(2) for _ in range(3)); self.stack = []; self.i = 0
    def feed(self, x):
        D = self.D
        if x == 'C': D[-1].deg += 1; D[0].deg += 1; D.append(Node(2))
        elif x == 'R': D.popleft(); D[-1].deg += 1; D[0].deg += 1
        elif x == 'L': D.pop(); D[-1].deg += 1; D[0].deg += 1
        elif x == 'S':
            j = self.idx[self.i] - 1
            D[-1].deg += 1; D[0].deg += 1; D[j].deg += 2
            right = deque(D[i] for i in range(j + 1))
            for _ in range(j): D.popleft()
            self.stack.append(D); self.D = right
        else:
            assert len(D) == 3
            if self.stack: self.D = self.stack.pop()
        self.i += 1


NAMES = 's1 s2 s3 s4 s5 s6 dl dr dl2 dr2 per offp offn depth sinceS sinceE known'.split()
CAT = ('s1', 's2', 's3', 's4', 's5', 's6', 'known')
KINDS4 = ('C?', 'R?', 'L?', 'E?')
CODE = {'C': 0, 'R': 1, 'L': 2, 'E': 3, 'S': 4}
_H = [[(f's{i}', 'id') for i in range(1, k + 1)] for k in range(0, 7)]
DEFAULT_SPEC = {k: [_H[2], _H[1], _H[3], _H[4], _H[5], _H[6],
                    [('dl', 'c9'), ('dr', 'c9'), ('s1', 'id')], [('dl', 'c9'), ('dr', 'c9'), ('per', 'lgf'), ('depth', 'c2')],
                    [('dl', 'c9'), ('dl2', 'c9'), ('s1', 'id')], [('dr', 'c9'), ('dr2', 'c9'), ('s1', 'id')],
                    [('per', 'lgf'), ('s1', 'id'), ('s2', 'id')], [('sinceS', 'c6'), ('sinceE', 'c6'), ('s1', 'id')]] for k in KINDS4}
HIST_SPEC = {k: [_H[2], _H[1], _H[3], _H[4], _H[5], _H[6]] for k in KINDS4}


def load_spec():
    try:
        from spec_eb import SPEC
        return SPEC
    except ImportError:
        return DEFAULT_SPEC


def eb_records(s):
    """per CLERS symbol: the raw decoder-known feature tuple F (see NAMES) and the symbol"""
    V = View(); X = Exact(s); h = [5] * 6; out = []
    for x in s:
        per = V.per if V.per is not None else 0
        F = (h[0], h[1], h[2], h[3], h[4], h[5], V.left(0) + 1, V.right(0) + 1, V.left(1) + 1, V.right(1) + 1,
             per, max(V.off, 0), max(-V.off, 0), len(V.stack), V.sinceS, V.sinceE, int(V.known))
        out.append((F, x))
        V.feed(x); X.feed(x); h = [CODE[x]] + h[:5]
        if x == 'E' and V.known and len(V.D) > 1: V.D[0].deg = X.D[0].deg
    return out


def lr_feats(F):
    """numeric features for the parametric (online logistic regression) predictor"""
    s1 = F[0]; dl, dr, dl2, dr2, per, offp, offn, depth = F[6:14]
    x = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    x[1 + s1] = 1.0
    x += [1.0 / per if per else 0.0, float(per == 0), 1.0 / dl if dl else 0.0, float(dl == 0), 1.0 / dr if dr else 0.0, float(dr == 0),
          1.0 / dl2 if dl2 else 0.0, 1.0 / dr2 if dr2 else 0.0, 1.0 / (1 + offp), 1.0 / (1 + offn), 1.0 / (1 + depth),
          float(dl == 3), float(dr == 3), float(per == 3), float(per == 4)]
    return x


def eb_cost(s, mode='cm', spec=None, lr=False, **kw):
    """ideal code length of the CLERS string s with cm2.Engine.  Binarisation C? R? L? E? (else S);
    mode 'kt' uses only the first context of each decision's spec."""
    from ctxspec import compile_spec
    spec = spec if spec is not None else load_spec()
    fns = [compile_spec(spec[k], NAMES) for k in KINDS4]
    from cm2 import OnlineLR
    E = Engine(mode, **kw); LR = OnlineLR() if (lr and mode == 'cm') else None
    for F, x in eb_records(s):
        c = CODE[x]
        if LR: xf = lr_feats(F)
        for i in range(4):
            y = int(c == i)
            if LR:
                E.bit(KINDS4[i], fns[i](F), y, (LR.predict(i, xf),)); LR.update(y)
            else: E.bit(KINDS4[i], fns[i](F), y)
            if y: break
    return E


def order_spec(k): return {kk: [_H[k]] for kk in KINDS4}


if __name__ == '__main__':
    from graphs2 import bench_graph, KINDS
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    for kind in KINDS:
        f, r, v0 = bench_graph(kind, n)
        s = clers(f, 0)
        old = {k: adaptive(s, k) / n for k in (1, 2, 3, 4)}
        ktb = {k: eb_cost(s, 'kt', order_spec(k)).total() / n for k in (1, 2, 3, 4)}
        kts = eb_cost(s, 'kt').total() / n
        cmh = eb_cost(s, 'cm', HIST_SPEC).total() / n
        cmf = eb_cost(s, 'cm').total() / n
        cml = eb_cost(s, 'cm', lr=True).total() / n
        print(f"{kind:8s} n={n}: EB 5-ary KT order-k {' '.join(f'{k}:{v:.3f}' for k, v in old.items())} | binarised KT order-k "
              f"{' '.join(f'{k}:{v:.3f}' for k, v in ktb.items())} | KT selected ctx {kts:.3f} | CM history only {cmh:.3f} | CM selected spec {cmf:.3f} | + parametric LR input {cml:.3f}", flush=True)
