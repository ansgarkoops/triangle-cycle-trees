# tct_rec.py  version 1  (2026-11-26)
"""Triangle-Cycle Tree (TCT) encoder / decoder -- RECORDING copy of tct.py.

Identical to tct.py except that encode() also returns code['rec'] with
  faces: (face, tc_index, kind)  kind = '0', '1' (TC faces) or 'T' (terminal face, tc = TC that sealed it)
  tcs:   (tc_index, parent_index, depth, lining_length, root_degree)   depth: T0 = 1
  z:     (vertex, tc_index) each time a childside walk returns to an earlier vertex (Z-vertex);
         the last return to c0, which closes the ring, does not count
  zloops:(vertex, loop_length, tc_index, closes_ring) every return of a childside walk
  zedges:(x, c, tc_index) backtrack edge: the walk went x -> c -> x, so edge xc is walked twice
         (the TC lies on both sides of it; a sealed loop of length 2)


Input: a triangulation of the sphere as oriented faces (a, b, c), CCW seen from
outside, and a root dart (r, v0).  Optionally a subgraph H (set of edges) for
general planar graphs (Section 6): one presence bit per edge of G.

One-pass form: the TC traversal seals a Z-loop the moment the childside walk
returns to an earlier occurrence and reads off its Y-dissection at once.
Pockets are then queued in the TWO-PASS discovery order:
    (occurrence of p0 that faces the pocket, CCW sector order at p0),
p0 = first lining vertex met in childside order, and the child traverses the
lining in the direction opposite to the parent's walk, p0 fixed.

Streams:
  root_deg : int
  syms     : '0' | 'N' | ('R', pops)   one per TC face (F0 of non-root TCs implicit)
  parens   : '(' | ')' | '|'           Y-dissection of every sealed loop of length >= 3
  cells    : 0/1                       one bit per triangular cell: 1 = pocket
  flags    : 0/1                       (general graphs) presence of each edge of G,
                                       in order of first appearance
"""
import itertools
from collections import deque, Counter


def third_map(faces):
    T = {}
    for a, b, c in faces:
        T[(a, b)] = c; T[(b, c)] = a; T[(c, a)] = b
    return T


def other(T, u, v, x):
    y1, y2 = T[(u, v)], T[(v, u)]
    return y2 if y1 == x else y1


def dissection_cells(L, chords):
    """inner faces of polygon 0..L-1 plus non-crossing chords (linear face tracing)"""
    nb = {v: [(v + 1) % L, (v - 1) % L] for v in range(L)}
    for a, b in chords: nb[a].append(b); nb[b].append(a)
    order = {v: sorted(nb[v], key=lambda w: (w - v) % L) for v in range(L)}
    where = {v: {w: i for i, w in enumerate(order[v])} for v in range(L)}
    seen, cells = set(), []
    for u in range(L):
        for v in order[u]:
            if (u, v) in seen or (v - u) % L == L - 1: continue
            cyc = []; a, b = u, v
            while (a, b) not in seen:
                seen.add((a, b)); cyc.append(a)
                lst = order[b]; i = where[b][a]
                a, b = b, lst[i - 1]
            cells.append(sorted(cyc))
    cells.sort()
    return cells


class Model:
    """Decoder-computable state: known neighbours (valence context) + edge order."""
    def __init__(self): self.nb = {}; self.ctx = []; self.edges = []
    def face(self, f):
        a, b, c = f
        for u, v in ((a, b), (b, c), (c, a)):
            if v not in self.nb.get(u, ()):
                self.edges.append(frozenset((u, v)))
            self.nb.setdefault(u, set()).add(v); self.nb.setdefault(v, set()).add(u)
    def deg(self, v): return len(self.nb.get(v, ()))
    def sym_ctx(self, p, c, ones, atp0, plen):
        t = ('s', min(self.deg(p), 9), min(ones, 3), min(self.deg(c), 6), atp0, plen)
        self.ctx.append(t); return t
    def par_ctx(self, v, i, L):
        t = ('p', min(self.deg(v), 9), i, L); self.ctx.append(t); return t


def child_lining(vs):
    """child traverses the cell opposite to the parent's (loop) order, p0 fixed"""
    return [vs[0]] + vs[1:][::-1]


# ---------------------------------------------------------------- encoder
def encode(faces, r, v0, H=None, check_two_pass=False, REC=None):
    if REC is None: REC = {}
    REC['faces'] = []; REC['tcs'] = []; REC['z'] = []; REC['zedges'] = []; REC['zloops'] = []
    T = third_map(faces)
    fk = frozenset
    M = Model()
    used = set()
    label, depth, tc_of = {}, {}, {}
    tcn = [0]
    syms, parens, cellbits = [], [], []
    sctx, pctx = [], []
    stats = Counter()
    two_pass_log = []

    def emit(f, kind='?'):               # f in the decoder's tuple order
        M.face(f); used.add(fk(f)); REC['faces'].append((tuple(f), tcn[0], kind))

    def intro(v, dep):
        assert v not in label, "vertex introduced twice"
        label[v] = len(label); depth[v] = dep; tc_of[v] = tcn[0]

    def case(x): stats['case:' + x] += 1

    def seal(loop, occ, pockets):
        L = len(loop)
        stats['loops'] += 1
        case('loop length 2 (edge walked twice)' if L == 2 else 'loop length 3' if L == 3 else 'loop length >=4')
        if L < 3: return
        idx = {v: i for i, v in enumerate(loop)}
        left = fk((loop[0], loop[1], T[(loop[0], loop[1])])) not in used
        chords = set()
        for i, g in enumerate(loop):     # scan the Q-sector at g
            nxt, prv = loop[(i + 1) % L], loop[i - 1]
            w = T[(g, nxt)] if left else T[(nxt, g)]
            u = nxt
            while w != prv:
                if w in idx: chords.add(tuple(sorted((i, idx[w]))))
                u, w = w, other(T, g, w, u)
        stats['ychords'] += len(chords)
        case('loop with 0 Y-chords' if not chords else 'loop with 1 Y-chord' if len(chords) == 1 else 'loop with >=2 Y-chords')
        ends = Counter(v for ch in chords for v in ch)
        if any(c >= 2 for c in ends.values()): case('vertex with >=2 Y-chords')
        if any(a <= c and d <= b and (a, b) != (c, d) for a, b in chords for c, d in chords): case('nested Y-chords')
        if any(b - a >= 2 and (a, b) in chords and b < L - 1 and a > 0 for a, b in chords): pass
        ncl = Counter(c[1] for c in chords); nop = Counter(c[0] for c in chords)
        for i in range(L):
            pctx.append(M.par_ctx(loop[i], i, L))
            parens.extend([')'] * ncl[i] + ['('] * nop[i] + ['|'])
        for c in dissection_cells(L, chords):
            vs = [loop[i] for i in c]
            y = T[(vs[0], vs[1])] if left else T[(vs[1], vs[0])]
            terminal = len(c) == 3 and y == vs[2]
            if len(c) == 3: cellbits.append(0 if terminal else 1)
            case('terminal face' if terminal else 'triangular pocket (separating triangle)' if len(c) == 3 else 'pocket with lining >=4')
            if terminal:
                emit(tuple(vs), 'T'); stats['terminal'] += 1
            else:
                assert y not in idx
                key = (occ[c[0]], c[1])  # (facing occurrence of p0, CCW rank at p0)
                pockets.append((key, vs, left)); stats['pockets'] += 1

    # ---- root TC
    intro(r, 0)
    seq = [v0]
    while T[(r, seq[-1])] != v0: seq.append(T[(r, seq[-1])])
    for v in seq: intro(v, 1)
    REC['tcs'].append((0, None, 1, 0, len(seq)))
    for i in range(len(seq)): emit((r, seq[i], seq[(i + 1) % len(seq)]), '1')
    stats['tc'] += 1; stats['tcfaces'] += len(seq)
    rp = []
    case('root degree 3' if len(seq) == 3 else 'root degree >=4')
    y0 = stats['ychords']
    seal(seq, list(range(len(seq))), rp)
    if stats['ychords'] > y0: case('root link has Y-chords')
    if len(rp) >= 2: case('root has >=2 pockets')
    rp.sort(key=lambda t: t[0])
    if check_two_pass:
        allf = {frozenset(f) for f in faces}
        star = {frozenset((r, seq[i], seq[(i + 1) % len(seq)])) for i in range(len(seq))}
        two_pass_log.append((reference_two_pass(T, star, allf, seq, set(seq)),
                             [(vs[0], frozenset(vs)) for _, vs, _ in rp]))
    queue = deque((vs, left, 2, 0) for _, vs, left in rp)

    while queue:
        vs, left, dep, par = queue.popleft()
        P = child_lining(vs); k = len(P)
        case('lining length 3' if k == 3 else 'lining length 4' if k == 4 else 'lining length >=5')
        rcount = Counter(); last = None
        tcn[0] += 1
        REC['tcs'].append((tcn[0], par, dep, len(vs), None))
        stats['tc'] += 1; stats['lining'] += k
        c0 = T[(P[1], P[0])] if left else T[(P[0], P[1])]
        region = pocket_faces(T, P, c0) if check_two_pass else None
        intro(c0, dep)
        emit((P[0], P[1], c0), '0'); stats['tcfaces'] += 1
        tcf = {frozenset((P[0], P[1], c0))}
        pi, c, prev, ones = 1, c0, P[0], 0
        path, occ, j = [c0], [0], 0
        walk = [c0]                       # occurrence sequence (two-pass check)
        pos = {c0: 0}
        pockets = []
        tc_returns = []
        while not (pi == k and c == c0):
            p = P[pi % k]
            x = other(T, p, c, prev)
            assert fk((p, c, x)) not in used
            tcf.add(fk((p, c, x)))
            sctx.append(M.sym_ctx(p, c, ones, pi == k, len(path)))
            if pi < k and x == P[(pi + 1) % k]:
                emit((p, c, x), '0'); stats['tcfaces'] += 1
                syms.append('0'); prev = p; pi += 1; ones = 0; last = '0'
                continue
            emit((p, c, x), '1'); stats['tcfaces'] += 1
            ones += 1; j += 1; walk.append(x)
            if x in pos:
                tc_returns.append((x, len(path) - pos[x]))   # every return of this TC's walk, in order
                s = pos[x]
                if len(path) - 1 - s == 1:        # walk went x -> c -> x: edge xc walked twice
                    REC['zedges'].append((x, c, tcn[0]))
                syms.append(('R', len(path) - 1 - s)); stats['Z'] += 1; last = 'R'
                rcount[x] += 1
                case('R with 1 pop' if len(path) - 1 - s == 1 else 'R with >=2 pops')
                if x == c0 and pi == k: case('closing R back to c0')
                loop, locc = path[s:], occ[s:]
                for v in path[s + 1:]: del pos[v]
                path, occ = path[:s + 1], occ[:s + 1]
                seal(loop, locc, pockets)
                occ[s] = j                # the walk now leaves x from its new occurrence
            else:
                intro(x, dep)
                syms.append('N'); path.append(x); occ.append(j); pos[x] = len(path) - 1; last = 'N'
            prev, c = c, x
        assert path == [c0]
        # Z-vertices: every return except the last return to c0, which closes the ring (the walk
        # can only get back to path == [c0] by returning to c0, so the last such return closes it)
        last_c0 = max((i for i, (x_, _) in enumerate(tc_returns) if x_ == c0), default=None)
        for i, (x_, L_) in enumerate(tc_returns):
            REC['zloops'].append((x_, L_, tcn[0], i == last_c0))
            if i != last_c0: REC['z'].append((x_, tcn[0]))
        if last in (None, '0'): case('TC closes with a 0-face')
        if len(walk) == 1: case('childside of one occurrence (wheel)')
        if any(v >= 2 for v in rcount.values()): case('Z-vertex returned to >=2 times')
        if sum(1 for _ in pockets) >= 2: case('TC with >=2 child pockets')
        keys = Counter(kk[0] for kk, _, _ in pockets)
        if any(v >= 2 for v in keys.values()): case('C-fan: >=2 pockets at one occurrence')
        if dep >= 3: case('TC at depth >=3')
        pockets.sort(key=lambda t: t[0])
        if check_two_pass:
            two_pass_log.append((reference_two_pass(T, tcf, region, walk, set(walk)),
                                 [(vs[0], frozenset(vs)) for _, vs, _ in pockets]))
        queue.extend((vs, left, dep + 1, tcn[0]) for _, vs, left in pockets)

    assert len(label) == len({v for f in faces for v in f}), "vertex not covered"
    assert len(used) == len({fk(f) for f in faces}), "face not covered"
    code = dict(root_deg=len(seq), syms=syms, parens=parens, cells=cellbits,
                label=label, depth=depth, tc_of=tc_of, stats=stats, sctx=sctx, pctx=pctx,
                ctx=M.ctx, edge_order=M.edges, two_pass=two_pass_log)
    if H is not None:
        code['flags'] = [1 if e in H else 0 for e in M.edges]
    code['rec'] = REC
    return code


# ------------------------------------------------- literal two-pass reference
def pocket_faces(T, P, c0):
    """all faces of the pocket bounded by lining P (flood fill; reference only)"""
    lin = {fk2(P[i], P[(i + 1) % len(P)]) for i in range(len(P))}
    start = frozenset((P[0], P[1], c0))
    R, st = {start}, [start]
    while st:
        f = st.pop()
        for u, v in itertools.combinations(f, 2):
            if fk2(u, v) in lin: continue
            (w,) = f - {u, v}
            g = frozenset((u, v, other(T, u, v, w)))
            if g not in R: R.add(g); st.append(g)
    return R


def fk2(u, v): return frozenset((u, v))


def reference_two_pass(T, tc_faces, region, walk, childverts):
    """Literal two-pass method on one TC.
    Pass 1: K = region minus the TC's faces; cells = components of K across edges
            that are neither K-boundary nor Y-chords (both ends on the frontier).
    Pass 2: walk the occurrences in order; at each, sweep its child-facing sector
            starting at its out-edge; a pocket is discovered at its first encounter."""
    K = {f for f in region if f not in tc_faces}
    def blocked(u, v, g):
        (w,) = g - {u, v}
        h = frozenset((u, v, other(T, u, v, w)))
        return h not in K or (u in childverts and v in childverts)
    cell_of, cells = {}, []
    for f in K:
        if f in cell_of: continue
        comp, st = {f}, [f]
        while st:
            g = st.pop()
            for u, v in itertools.combinations(g, 2):
                if blocked(u, v, g): continue
                (w,) = g - {u, v}
                h = frozenset((u, v, other(T, u, v, w)))
                if h not in comp: comp.add(h); st.append(h)
        for g in comp: cell_of[g] = len(cells)
        cells.append(comp)
    pocket = [bool({v for g in comp for v in g} - childverts) for comp in cells]
    walk = list(walk)
    if len(walk) > 1 and walk[-1] == walk[0]: walk.pop()
    order, found = [], set()
    m = len(walk)
    for jx in range(m if m > 1 else 0):
        v, u = walk[jx], walk[(jx + 1) % m]
        start = [y for y in (T[(v, u)], T[(u, v)]) if frozenset((v, u, y)) in K]
        if not start: continue
        y, prevn = start[0], u
        while frozenset((v, prevn, y)) in K:
            ci = cell_of[frozenset((v, prevn, y))]
            if pocket[ci] and ci not in found: found.add(ci); order.append((v, ci))
            prevn, y = y, other(T, v, y, prevn)
    assert len(order) == sum(pocket), "pass 2 missed a pocket"
    return [(v, frozenset({x for g in cells[ci] for x in g} & childverts)) for v, ci in order]


# ---------------------------------------------------------------- decoder
def decode(code):
    syms = iter(code['syms']); parens = iter(code['parens']); cells = iter(code['cells'])
    M = Model()
    faces = []
    nv = [0]

    def emit(f): M.face(f); faces.append(f)

    def new():
        nv[0] += 1; return nv[0] - 1

    def seal(loop, occ, pockets):
        L = len(loop)
        if L < 3: return
        chords, stack = [], []
        for i in range(L):
            M.par_ctx(loop[i], i, L)
            while True:
                t = next(parens)
                if t == ')': chords.append((stack.pop(), i))
                elif t == '(': stack.append(i)
                else: break
        assert not stack
        for c in dissection_cells(L, chords):
            vs = [loop[i] for i in c]
            if len(c) == 3 and next(cells) == 0: emit(tuple(vs))
            else: pockets.append(((occ[c[0]], c[1]), vs))

    r = new()
    seq = [new() for _ in range(code['root_deg'])]
    for i in range(len(seq)): emit((r, seq[i], seq[(i + 1) % len(seq)]))
    rp = []
    seal(seq, list(range(len(seq))), rp)
    rp.sort(key=lambda t: t[0])
    queue = deque(vs for _, vs in rp)
    while queue:
        P = child_lining(queue.popleft()); k = len(P)
        c0 = new(); emit((P[0], P[1], c0))
        pi, c, ones = 1, c0, 0
        path, occ, j = [c0], [0], 0
        pockets = []
        while not (pi == k and c == c0):
            p = P[pi % k]
            M.sym_ctx(p, c, ones, pi == k, len(path))
            t = next(syms)
            if t == '0':
                emit((p, c, P[(pi + 1) % k])); pi += 1; ones = 0; continue
            ones += 1; j += 1
            if t == 'N':
                x = new(); emit((p, c, x)); path.append(x); occ.append(j)
            else:
                s = len(path) - 1 - t[1]; x = path[s]
                emit((p, c, x))
                loop, locc = path[s:], occ[s:]
                path, occ = path[:s + 1], occ[:s + 1]
                seal(loop, locc, pockets)
                occ[s] = j
            c = x
        pockets.sort(key=lambda t: t[0])
        queue.extend(vs for _, vs in pockets)
    decode.ctx = M.ctx
    decode.edge_order = M.edges
    return faces


def decode_general(code):
    """Section 6: rebuild G, keep the edges whose presence bit is 1."""
    faces = decode(code)
    keep = {e for e, b in zip(decode.edge_order, code['flags']) if b}
    n = 1 + code['root_deg'] + sum(1 for t in code['syms'] if t == 'N') + 0
    verts = {v for f in faces for v in f}
    return verts, keep, faces
