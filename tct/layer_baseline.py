"""layer_baseline: a BFS-layer coder in the style of Bajaj, Pascucci & Zhuang (DCC 1999 /
Comput. Geom. 14, 1999), WITHOUT the pockets and the tree of the TCT coder.

Same input, same root dart (r, v0), same root star as lazy2.  Then, for every vertex layer
k = 1, 2, ... (k = BFS distance; it holds by construction, asserted in the tests):

  contours   The contours of layer k are the closed child-side loops that the strip walks of
             layer k-1 sealed (Bajaj transmits the layout of every vertex layer explicitly; here it
             is implied by the strip symbols, see C2).  They are the boundary cycles of the ball
             of radius k-1 plus its strips, every vertex at distance k.  They form a FLAT list per
             layer, sorted by decoder label; every contour starts at its smallest label and is
             walked with the unexplored side on the left.  Nothing is inherited from the walk that
             sealed a contour: no parent region, no start point or direction handed down.

  bubbles    Bajaj's bubbles of triangle layer k = faces with all three vertices in layer k
             (the brief's "all three at distance k+1" seen from layer k-1).  They are coded FIRST,
             per contour, with explicit positions on the contour: every contour edge is scanned
             once, a flag says whether the unexplored face on it is a bubble; if so its third
             vertex is coded as the offset along the contour (unary, contexts), the face is
             emitted and the contour splits into two contours of the same layer (flat work list).
             Prefix property: after the bubbles of layer k the decoder holds exactly the
             ball of radius k (vertices at distance <= k and every face among them).

  strips     Each contour (now bubble-free) is walked as ONE strip-like traversal along the
             contour, one symbol per face of the strip, with exactly the peeling symbols of
             lazy2 (so the per-face decisions are not the variable of the experiment):
                N      new vertex of layer k+1
                L(d)   the third vertex is the contour vertex d steps ahead (d = 1: advance on
                       the contour; d >= 2: a layer-k chord; the skipped part of the contour is
                       a further contour of the SAME layer, appended to the flat work list)
                P(q)   return to an earlier vertex of layer k+1 (rank q back along the walk's
                       child side)
             The first face of every walk is forced to be N (bubbles are gone, and nothing inside
             a contour is known yet), so a walk costs no start decision.  A return P does NOT
             create a pocket: the loop it closes is simply part of the next layer's contours,
             which the decoder recomputes from the complex.

Encoder and decoder run this ONE routine (as lazy2); the only difference is the source of the
next symbol (oracle on the real graph vs model).  Contexts see decoder state only.

Choices the paper leaves open (or that differ from its text), all written down:
  C1  Contour = closed cycle of layer-k vertices bounding one unexplored disk (Bajaj: maximal
      paths of transversal edges split at branching points).  A vertex shared by several
      contours is Bajaj's branching point.  The contours cannot be recomputed from the decoded
      faces alone: where two contours touch at a branching point the cyclic order of the fans
      around it is not determined by the faces, which is why Bajaj codes the layout explicitly.
  C2  Layout of the next vertex layer (number of contours, their lengths, branching vertices,
      Bajaj Sec. 3.1) is NOT transmitted up front; it is implied by the N / P symbols.
  C3  March bits (never defined in the paper) are read as: per strip face, advance on the parent
      contour (L) or on the child contour (N / P).  Chords L(d>=2) and returns P(q) are coded
      with the same unary location decisions and contexts as TCT (Bajaj: local indices of
      ceil(log2 n) bits; a stronger reading is used so the baseline is not handicapped).
  C4  Bubbles are coded before the strips of their layer (Bajaj attaches them to strips as
      "exceptional strips"); per contour edge one flag, then the offset (Bajaj: start vertex,
      span, count, relative triples, ~6 bits per bubble triangle).
  C5  Order: contours by smallest label; split parts / skipped parts go to the front of the
      layer's work list (local continuation).  No fans are needed (every face is reached).
"""
from collections import deque
from tct import third_map
from lazy2 import State, pos_of
from model2 import Model, NAMES as TNAMES, CAT as TCAT
from ctxspec import compile_spec

# ---- decision kinds and features (model2's, plus two bubble-scan features for 'N?' / 'side')
NAMES = {k: list(v) for k, v in TNAMES.items()}
NAMES['N?'] = NAMES['N?'] + ['scan', 'nbub']
NAMES['side'] = NAMES['N?']
CAT = TCAT

DEFAULT_SPEC = {
    'N?': [[('st', 'id'), ('dp', 'c9'), ('dc', 'c6'), ('per', 'l4')], [('a', 'l4'), ('dp', 'c6'), ('per', 'l4'), ('zc', 'c1')],
           [('st', 'id'), ('gp', 'c3'), ('gc', 'c3'), ('scan', 'c2')], [('dc', 'c6'), ('h1', 'id'), ('b', 'c2')],
           [('rem', 'c3'), ('b', 'c3'), ('a', 'c3'), ('h1', 'id')]],
    'side': [[('dc', 'c6'), ('b', 'c3'), ('rem', 'c3'), ('a', 'c3')], [('dp', 'c9'), ('h1', 'id')], [('rem', 'c6'), ('b', 'c6')]],
    'loc': [[('e', 'c6'), ('m', 'c4'), ('sd', 'id')], [('e', 'c6'), ('m', 'c4'), ('far', 'c3')],
            [('j', 'c3'), ('dj', 'c9'), ('m', 'c2'), ('sd', 'id')], [('e', 'c6'), ('per2', 'lgf')]],
}


def load_spec():
    try:
        from spec_layer import SPEC
        return SPEC
    except ImportError:
        return DEFAULT_SPEC


class LModel(Model):
    """model2.Model with the layer coder's feature lists; also books bits per category."""
    def __init__(self, engine=None, spec=None, tied=True, **kw):
        from cm2 import Engine
        from tied2 import Tied
        self.E = engine if engine is not None else Engine(**kw)
        self.T = Tied() if (tied and self.E.mode == 'cm') else None
        spec = spec if spec is not None else load_spec()
        self.ctx = {k: compile_spec(spec[k], NAMES[k]) for k in NAMES}
        self.cat = 'strip'; self.book = {}; self.scan = 0; self.nbub = 0

    def dec(self, kind, F, y, ext=None):
        if kind != 'loc' and len(F) == 21: F = F + (0, 0)
        b0 = self.E.total()
        y = self.E.bit(kind, self.ctx[kind](F), y, ext)
        key = (self.cat, kind if kind != 'loc' else ('loc', F[0]))
        self.book[key] = self.book.get(key, 0.0) + self.E.total() - b0
        return y

    def root(self, d):
        self.cat = 'root'; return self.E.gamma('root', d)

    def bubble(self, S, sym):
        """the face on contour edge P0P1: 'I' (strip face) or ('T', m) (bubble, third vertex P[m]).
        Same decisions as a TCT region start (kind 'N?' with st=1, then unary 'loc' with sd=2),
        plus the scan position and the number of bubbles already found in this layer."""
        self.cat = 'bubble-chord' if getattr(self, 'late', False) else 'bubble'
        k = S.k; P = S.P; deg = S.deg; fc = S.fc; o = S.origin
        p0 = P[0]; p1 = P[1]; d0 = deg[p0]; d1 = deg[p1]
        F = (1, k, 1, k - 2, 0, 1, d1, d0, 0, 0, 6, 6, deg[P[2]], deg[P[k - 1]], k, d1 - fc[p1], d0 - fc[p0], 0, o, S.dep, 0,
             self.scan, self.nbub)
        if self.dec('N?', F, None if sym is None else int(sym == 'I')): return 'I'
        L = k - 2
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

    def peel(self, S, sym):
        self.cat = 'strip'
        return Model.peel(self, S, sym)


class Recorder(LModel):
    """records (F, bit) per kind instead of coding (offline context search)"""
    def __init__(self): self.rec = {}; self.E = None; self.T = None; self.cat = ''; self.scan = 0; self.nbub = 0
    def root(self, d): return d
    def dec(self, kind, F, y, ext=None):
        if kind != 'loc' and len(F) == 21: F = F + (0, 0)
        self.rec.setdefault(kind, []).append((F, y)); return y


def layer_run(model, faces=None, r=None, v0=None):
    """encode (faces given) or decode (faces None).  Returns dict(faces, depth, real, lab, marks, stats).
    marks[k] = (faces decoded after the contour bubbles of layer k, after all of layer k);
    the second number = every face whose smallest vertex distance is <= k."""
    enc = faces is not None
    nb = []; deg = []; fc = []; out = []; depth = []
    real = []; lab = {}; used = set(); model.real = real
    Tk = {}                         # decoded CCW faces: Tk[(a, b)] = c
    opn = set()                     # open half-edges (u, x): no decoded face on the left, one on the right
    if enc:
        T = third_map(faces)
    S = State(); S.deg = deg; S.fc = fc; S.nb = nb; S.hh = 0
    stats = dict(contours=0, branching=0, bubbles=0, chords=0, returns=0, walks=0, layers=0)

    def new(dep, rv=None):
        v = len(deg); nb.append(set()); deg.append(0); fc.append(0); depth.append(dep)
        if enc:
            assert rv not in lab, "vertex introduced twice"
            lab[rv] = v; real.append(rv)
        return v

    def emit(a, b, c):
        """(a, b, c) counter-clockwise"""
        out.append((a, b, c))
        for u, v in ((a, b), (b, c), (c, a)):
            if v not in nb[u]:
                nb[u].add(v); nb[v].add(u); deg[u] += 1; deg[v] += 1
            assert (u, v) not in Tk
            Tk[(u, v)] = (c if (u, v) == (a, b) else a if (u, v) == (b, c) else b)
            opn.discard((u, v))
            if (v, u) not in Tk: opn.add((v, u))
        fc[a] += 1; fc[b] += 1; fc[c] += 1
        if enc:
            f = frozenset((real[a], real[b], real[c]))
            assert f not in used, "face emitted twice"
            used.add(f)
            assert T[(real[a], real[b])] == real[c], "orientation"

    def third(u, v):
        """real third vertex of the unexplored face left of u -> v (encoder oracle)"""
        y = T[(real[u], real[v])]
        assert frozenset((real[u], real[v], y)) not in used
        return y

    def canonical(Ws):
        """flat list of contours, each a simple cycle rotated to start at its smallest label"""
        out_ = []
        for W in Ws:
            assert len(set(W)) == len(W), "contour not simple"
            i = W.index(min(W)); out_.append(W[i:] + W[:i])
        out_.sort()
        return out_

    # ---------------- root star (layer 0), exactly as lazy2
    if enc:
        rseq = [v0]
        while T[(r, rseq[-1])] != v0: rseq.append(T[(r, rseq[-1])])
        rd = model.root(len(rseq))
    else:
        rd = model.root(None)
    R = new(0, r if enc else None)
    seq = [new(1, rseq[i] if enc else None) for i in range(rd)]
    for i in range(rd): emit(R, seq[i], seq[(i + 1) % rd])
    marks = {0: 0}
    nxt = [[seq[0]] + seq[1:][::-1]]          # contour of layer 1: the star's rim, unexplored side on the left

    def scan(W, strip_known, work_out):
        """bubble scan of contour W: one flag per contour edge not yet known to carry a strip face;
        a bubble splits W (both parts are scanned too).  Bubble-free parts go to work_out."""
        todo = [W]
        while todo:
            W = todo.pop(); m = len(W)
            if m < 3: continue
            assert all(depth[v] == k for v in W) and len(set(W)) == m
            split = False
            for i in range(m):
                u, v = W[i], W[(i + 1) % m]
                if (u, v) in strip_known: continue
                P = W[i:] + W[:i]
                S.P = P; S.k = m; S.dep = k + 1; S.origin = 0
                sym = None
                if enc:
                    y = third(u, v)
                    if y in lab:
                        xl = lab[y]
                        assert xl in P[2:], "bubble third vertex not on the contour"
                        sym = ('T', P.index(xl))
                    else: sym = 'I'
                sym = model.bubble(S, sym); model.scan += 1
                if sym == 'I':
                    strip_known.add((u, v)); continue
                d = sym[1]; x = P[d]
                emit(u, v, x); stats['bubbles'] += 1; model.nbub += 1
                todo.append(P[d:] + [P[0]]); todo.append(P[1:d + 1])
                split = True; break
            if not split: work_out.append(W)

    k = 1
    while nxt:
        stats['layers'] += 1
        # ================= bubbles of layer k (on the contours)
        model.scan = 0; model.nbub = 0; model.late = False
        cont = canonical(nxt); nxt = []
        stats['contours'] += len(cont)
        cnt = {}
        for W in cont:
            for v in W: cnt[v] = cnt.get(v, 0) + 1
        stats['branching'] += sum(1 for v in cnt if cnt[v] > 1)
        strip_known = set(); ready = []
        for W in cont: scan(W, strip_known, ready)
        marks[k] = len(out)
        # ================= strips of layer k
        work = deque((W, 0) for W in canonical(ready))
        while work:
            P, origin = work.popleft()
            if origin == 1:             # part cut off by a chord: its chord edge is a new contour edge
                model.late = True; b0 = stats['bubbles']; parts = []
                scan(P, strip_known, parts)
                stats['late_bubbles'] = stats.get('late_bubbles', 0) + stats['bubbles'] - b0
                model.late = False
                for D in reversed(parts): work.appendleft((D, 2))
                continue
            kk = len(P)
            assert kk >= 3 and all(depth[v] == k for v in P)
            stats['walks'] += 1
            S.P = P; S.k = kk; S.dep = k + 1; S.origin = origin
            pos_l = {v: i for i, v in enumerate(P)}
            if enc:
                y = third(P[0], P[1]); assert y not in lab, "walk start must be a new vertex"
            c0 = new(k + 1, y if enc else None); emit(P[0], P[1], c0)      # forced N, no decision
            pi, c = 1, c0
            path = [c0]; deferred = []
            S.path = path; S.b = 0; S.ones = 0; S.zc = 0; S.h1 = 0; S.h2 = 0; S.steps = 0; S.kids = 0
            S.hh = (S.hh << 3) & 0xffffff
            while not (pi == kk and c == c0):
                p = P[pi % kk]
                S.pi = pi; S.rem = kk - pi; S.p = p; S.c = c
                sym = None
                if enc:
                    x = third(c, p)
                    if x not in lab: sym = ('N',)
                    else:
                        xl = lab[x]
                        if xl in pos_l:
                            tgt = pos_l[xl] if pos_l[xl] else kk
                            assert tgt > pi, "chord to a passed contour vertex"
                            sym = ('L', tgt - pi)
                        else:
                            s = pos_of(path, xl)
                            assert s < S.b, "return to a path vertex already adjacent to p"
                            sym = ('P', S.b - s)
                sym = model.peel(S, sym)
                t = sym[0]
                S.steps += 1
                if t == 'L':
                    d = sym[1]; tgt = pi + d; assert 1 <= d <= kk - pi
                    emit(c, p, P[tgt % kk])
                    if d >= 2:
                        deferred.append((P[pi:tgt + 1] if tgt < kk else P[pi:] + [P[0]], 1)); stats['chords'] += 1
                    pi = tgt; S.b = len(path) - 1; S.ones = 0; S.zc += 1
                    S.h2 = S.h1; S.h1 = 1 if d == 1 else 2; S.hh = ((S.hh << 3) | S.h1) & 0xffffff
                    continue
                S.ones += 1; S.zc = 0
                if t == 'N':
                    x = new(k + 1, x if enc else None); emit(c, p, x); path.append(x)
                    S.h2 = S.h1; S.h1 = 3; S.hh = ((S.hh << 3) | 3) & 0xffffff
                else:
                    q = sym[1]; assert 1 <= q <= S.b
                    s = S.b - q; x = path[s]; emit(c, p, x); stats['returns'] += 1
                    ll = len(path) - s
                    if ll >= 3: S.kids += 1; nxt.append(path[s:])
                    del path[s + 1:]; S.b = s
                    S.h2 = S.h1; S.h1 = 4 if ll == 2 else 5; S.hh = ((S.hh << 3) | S.h1) & 0xffffff
                c = x
            assert path == [c0]
            for D in reversed(deferred): work.appendleft(D)
        marks[k] = (marks[k], len(out))
        k += 1

    if enc:
        assert len(lab) == len({v for f in faces for v in f}), "vertex not covered"
        assert len(used) == len(faces), "face not covered"
    return dict(faces=out, depth=depth, real=real, lab=lab, marks=marks, stats=stats)
