"""Valence (degree) coder baseline: Touma & Gotsman (GI 1998) conquest, with an optional
Alliez & Desbrun (Eurographics 2001) style focus rule, on the SAME machinery as lazy2 / eb2 /
layer_baseline (cm2.Engine, greedy context search on the tuning graphs, real arithmetic coding).

Conquest (closed genus-0 triangulation, so there are never MERGE symbols):
  * active loop L = cycle of vertices, L[0] = focus f, L[1] = s, L[-1] = p; the unconquered
    face on (L[i], L[i+1]) is the face that contains the directed edge L[i] -> L[i+1];
  * the next face is always the one on (f, s); its third vertex x is
      - forced  x = p   if f has no free edge left (free = valence - edges already decoded),
      - forced  x = s2  if s has no free edge left (s2 = L[2]),
      - otherwise one coded symbol:
          ADD(d)   x is a new vertex of valence d, inserted between f and s,
          P        x = p   (only possible if f also lies on another loop of the stack),
          S2       x = s2  (only possible if s also lies on another loop of the stack),
          SPLIT(j) x = L[j], 2 <= j <= |L|-2: the loop splits into [x, s .. L[j-1]] (pushed)
                   and [f, x .. p] (continued).  Only vertices with >= 2 free edges qualify.
  * when f leaves the loop the next focus is p, the next vertex along the old boundary
    (Touma-Gotsman, 'tg'; the conquest spirals around the mesh), s ('tgs', a variant kept for
    comparison only), or the loop vertex with the fewest free edges, ties to the nearest one
    after f ('ad', Alliez-Desbrun's adaptive conquest).
Every pruning above is decoder knowledge (valences are transmitted with ADD), so encoder and
decoder run literally the same routine; the encoder only consults an oracle for x.

Binarisation (each a cm2 decision kind):  'add?'  then for ADD  'v6?' (d = 6?), 'v>6?', 'vu'
(unary away from 6, stopping at 3);  otherwise 'p?', 's2?', then 'spl' (unary over the admissible
split vertices in loop order).  The three root valences use the same valence kinds.
"""
from tct import third_map
from cm2 import Engine
from ctxspec import compile_spec

FEAT = ['ff', 'fs', 'df', 'ds', 'per', 'h1', 'h2', 'stk', 'since', 'fan', 'pok', 's2ok', 'nsp',
        'fp', 'fs2', 'cur', 'j', 'm', 'mu']
NAMES = {k: FEAT for k in ('add?', 'v6?', 'v>6?', 'vu', 'p?', 's2?', 'spl')}
CAT = set()

DEFAULT_SPEC = {
    'add?': [[('ff', 'c4'), ('fs', 'c4'), ('pok', 'c1'), ('s2ok', 'c1')], [('nsp', 'l4'), ('per', 'l4')], [('since', 'l4')]],
    'v6?': [[('h1', 'c9'), ('h2', 'c9')], [('ff', 'c4'), ('df', 'c9')], [('fs', 'c4'), ('ds', 'c9')]],
    'v>6?': [[('h1', 'c9'), ('h2', 'c9')], [('ff', 'c4'), ('df', 'c9')], [('fs', 'c4'), ('ds', 'c9')]],
    'vu': [[('cur', 'c9'), ('h1', 'c9')], [('cur', 'c9'), ('df', 'c9')]],
    'p?': [[('ff', 'c4'), ('fp', 'c4')]],
    's2?': [[('fs', 'c4'), ('fs2', 'c4')]],
    'spl': [[('j', 'l4'), ('m', 'l4')], [('mu', 'c2'), ('j', 'c4')]],
}


def load_spec(focus='tg'):
    try:
        if focus == 'ad': from spec_valence_ad import SPEC
        else: from spec_valence import SPEC
        return SPEC
    except ImportError:
        return DEFAULT_SPEC


class VModel:
    """codes the decisions with a cm2.Engine ('kt': ctxs[0] only; 'cm': mixing of all contexts)"""
    def __init__(self, mode='cm', engine=None, spec=None, focus='tg'):
        self.E = engine if engine is not None else Engine(mode)
        spec = spec or load_spec(focus)
        self.ctx = {k: compile_spec(spec.get(k) or DEFAULT_SPEC[k], NAMES[k]) for k in NAMES}
    def dec(self, kind, F, y):
        return self.E.bit(kind, self.ctx[kind](F), y)
    def bits(self): return self.E.total()


class Recorder:
    """records (F, bit) per kind (offline context search); the coded value is the encoder's"""
    def __init__(self): self.rec = {}
    def dec(self, kind, F, y):
        self.rec.setdefault(kind, []).append((F, y)); return y


def valence_run(model, faces=None, r=None, v0=None, focus='tg'):
    """encode (faces given) or decode (faces None).  Returns dict(faces, lab, stats)."""
    enc = faces is not None
    deg = []; cnt = []; mult = []; real = []; lab = {}; out = []
    stats = dict(add=0, splits=0, p=0, s2=0, forced=0)
    if enc:
        T = third_map(faces)
        rdeg = {}
        for a, b, c in faces:
            for v in (a, b, c): rdeg[v] = rdeg.get(v, 0) + 1     # faces at v = valence on a sphere
    H = [0, 0]                       # last two coded valences
    since = [0]

    def F(ff, fs, df, ds, per, stk, fan, pok, s2ok, nsp, fp, fs2, cur=0, j=0, m=0, mu=0):
        return (ff, fs, df, ds, per, H[0], H[1], stk, since[0], fan, pok, s2ok, nsp, fp, fs2, cur, j, m, mu)

    def code_valence(d, ctx):
        """d = true valence (encoder) or None (decoder); ctx = F(...) without cur"""
        base = list(ctx)
        ci = FEAT.index('cur')
        def f_(cur): base[ci] = cur; return tuple(base)
        y = model.dec('v6?', f_(6), None if d is None else int(d == 6))
        if y: v = 6
        else:
            up = model.dec('v>6?', f_(6), None if d is None else int(d > 6))
            if up:
                v = 7
                while not model.dec('vu', f_(v), None if d is None else int(d == v)): v += 1
            else:
                v = 5
                while v > 3 and not model.dec('vu', f_(-v), None if d is None else int(d == v)): v -= 1
        H[1] = H[0]; H[0] = v
        return v

    def new(rv, d):
        v = len(deg); deg.append(d); cnt.append(0); mult.append(1)
        if enc: lab[rv] = v; real.append(rv)
        return v

    def emit(a, b, c):
        out.append((a, b, c))

    # ---- root face (r, v0, w); its outside is the unconquered region
    if enc:
        w = T[(r, v0)]; root = (r, v0, w)
    else:
        root = (None, None, None)
    rl = []
    for rv in root:
        z = F(0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0)
        d = code_valence(rdeg[rv] if enc else None, z)
        rl.append(new(rv, d))
    a, b, c = rl
    emit(a, b, c)
    for v in rl: cnt[v] = 2
    L = [b, a, c]                    # pairs b->a, a->c, c->b are the reverses of the root face's edges
    stack = []

    def pick_focus(L, start=0):
        """'ad': rotate L so that the vertex with the fewest free edges is first"""
        if focus != 'ad' or len(L) <= 3: return L
        k = len(L); best = None
        for i in range(k):
            q = (start + i) % k; v = L[q]; fr = deg[v] - cnt[v]
            if best is None or fr < best[0]: best = (fr, q)
        q = best[1]
        return L[q:] + L[:q]

    while True:
        if len(L) == 2:
            for v in L: mult[v] -= 1
            if not stack: break
            L = pick_focus(stack.pop()); continue
        f, s, p = L[0], L[1], L[-1]
        s2 = L[2]
        ff = deg[f] - cnt[f]; fs = deg[s] - cnt[s]
        per = len(L)
        if enc:
            rx = T[(real[f], real[s])]
            xl = lab.get(rx)
        if ff == 0 or fs == 0:
            assert not (ff == 0 and fs == 0) or per == 3, 'inconsistent valences'
            stats['forced'] += 1
            x = p if ff == 0 else s2
            if enc: assert xl == x, 'forced face mismatch'
            kind = 'P' if ff == 0 else 'S2'
        else:
            pok = int(mult[f] > 1 and (per == 3 or deg[p] - cnt[p] >= 1))
            s2ok = int(mult[s] > 1 and (per == 3 or deg[s2] - cnt[s2] >= 1)) if per > 3 else 0
            cand = [j for j in range(3, per - 1) if deg[L[j]] - cnt[L[j]] >= 2]
            # j = 2 is s2 and j = per-1 is p; true splits are 3 <= j <= per-2
            nsp = len(cand)
            fp = deg[p] - cnt[p]; fs2 = deg[s2] - cnt[s2]
            fan = cnt[f]
            ctx = F(ff, fs, deg[f], deg[s], per, len(stack), fan, pok, s2ok, nsp, fp, fs2)
            if enc:
                if xl is None: sym = 'A'
                elif xl == p: sym = 'P'
                elif xl == s2 and per > 3: sym = 'S2'
                else: sym = 'X'
            other = pok + s2ok + nsp
            if other == 0:
                isadd = 1
                if enc: assert sym == 'A', 'no admissible non-ADD option'
            else:
                isadd = model.dec('add?', ctx, int(sym == 'A') if enc else None)
            if isadd:
                kind = 'A'
            else:
                kind = None
                if pok and (s2ok or nsp):
                    if model.dec('p?', ctx, int(sym == 'P') if enc else None): kind = 'P'
                elif pok and not (s2ok or nsp): kind = 'P'
                if kind is None:
                    if s2ok and nsp:
                        if model.dec('s2?', ctx, int(sym == 'S2') if enc else None): kind = 'S2'
                    elif s2ok and not nsp: kind = 'S2'
                if kind is None:
                    kind = 'X'
                    if enc:
                        assert sym == 'X', 'symbol not admissible'
                        jx = L.index(xl); assert jx in cand, 'split vertex not admissible'
                    m = len(cand); sel = None
                    for t, j in enumerate(cand):
                        if t == m - 1: sel = j; break
                        base = list(ctx)
                        base[FEAT.index('j')] = t; base[FEAT.index('m')] = m - t; base[FEAT.index('mu')] = mult[L[j]]
                        if model.dec('spl', tuple(base), int(j == jx) if enc else None): sel = j; break
                    x = L[sel]
                elif enc:
                    assert sym == kind, 'symbol mismatch'
        # ---- apply
        since[0] += 1
        if kind == 'A':
            stats['add'] += 1
            d = code_valence(rdeg[rx] if enc else None, ctx)
            x = new(rx if enc else None, d)
            emit(f, s, x); cnt[f] += 1; cnt[s] += 1; cnt[x] = 2
            L.insert(1, x)
        elif kind == 'P':
            stats['p'] += 1
            emit(f, s, p)
            if per > 3: cnt[s] += 1; cnt[p] += 1
            mult[f] -= 1
            L.pop(0)
            if per > 3:
                if focus == 'tg': L = [L[-1]] + L[:-1]      # next focus: p, along the old boundary
                else: L = pick_focus(L)
        elif kind == 'S2':
            stats['s2'] += 1
            emit(f, s, s2)
            if per > 3: cnt[f] += 1; cnt[s2] += 1
            mult[s] -= 1
            L.pop(1)
        else:
            stats['splits'] += 1; since[0] = 0
            j = L.index(x)
            emit(f, s, x); cnt[f] += 1; cnt[s] += 1; cnt[x] += 2
            mult[x] += 1
            L1 = [x] + L[1:j]
            L2 = [f] + L[j:]
            stack.append(L1)
            L = L2
    return dict(faces=out, lab=lab, stats=stats, n=len(deg))
