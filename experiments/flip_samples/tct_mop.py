# tct_mop.py  version 1.1  (2026-12-19): also records lining vertices and depth per TC
# was: tct_mop.py version 1.0 (2026-12-16): copy of tct.py (oeis-copy 1.1) that also records each TC's MOP signature
# was: tct.py  version (oeis-copy) 1.1  (2026-12-15): uploaded tct.py with a per-depth TC count and a per-TC record (lining, word, children, introduced) added
"""Triangle-Cycle Tree (TCT) encoder / decoder.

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
def encode(faces, r, v0, H=None, check_two_pass=False):
    T = third_map(faces)
    fk = frozenset
    M = Model()
    used = set()
    label, depth = {}, {}
    syms, parens, cellbits = [], [], []
    sctx, pctx = [], []
    stats = Counter()
    two_pass_log = []
    mop = []

    def emit(f):                         # f in the decoder's tuple order
        M.face(f); used.add(fk(f))

    def intro(v, dep):
        assert v not in label, "vertex introduced twice"
        label[v] = len(label); depth[v] = dep

    def seal(loop, occ, pockets):
        L = len(loop)
        stats['loops'] += 1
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
        sig = []
        ncl = Counter(c[1] for c in chords); nop = Counter(c[0] for c in chords)
        for i in range(L):
            pctx.append(M.par_ctx(loop[i], i, L))
            parens.extend([')'] * ncl[i] + ['('] * nop[i] + ['|'])
        for c in dissection_cells(L, chords):
            vs = [loop[i] for i in c]
            y = T[(vs[0], vs[1])] if left else T[(vs[1], vs[0])]
            terminal = len(c) == 3 and y == vs[2]
            if len(c) == 3: cellbits.append(0 if terminal else 1)
            sig.append('T' if terminal else ('B' if len(c) == 3 else 'C%d' % len(c)))
            if terminal:
                emit(tuple(vs)); stats['terminal'] += 1
            else:
                assert y not in idx
                key = (occ[c[0]], c[1])  # (facing occurrence of p0, CCW rank at p0)
                pockets.append((key, vs, left)); stats['pockets'] += 1
        mop.append(('seal', L, tuple(sorted(chords)), tuple(sig)))

    # ---- root TC
    intro(r, 0)
    seq = [v0]
    while T[(r, seq[-1])] != v0: seq.append(T[(r, seq[-1])])
    for v in seq: intro(v, 1)
    for i in range(len(seq)): emit((r, seq[i], seq[(i + 1) % len(seq)]))
    stats['tc'] += 1; stats['tcfaces'] += len(seq)
    rp = []
    seal(seq, list(range(len(seq))), rp)
    rp.sort(key=lambda t: t[0])
    if check_two_pass:
        two_pass_log.append((reference_two_pass(T, used, None, seq, list(range(len(seq))) + [0], set(seq)),
                             [(vs[0], frozenset(vs)) for _, vs, _ in rp]))
    queue = deque((vs, left, 2) for _, vs, left in rp)
    tcrec = [('root', len(seq), len(rp), len(seq), tuple(mop), [r], 1)]

    while queue:
        vs, left, dep = queue.popleft()
        P = child_lining(vs); k = len(P)
        stats['tc'] += 1; stats['lining'] += k; stats[('d', dep)] += 1
        c0 = T[(P[1], P[0])] if left else T[(P[0], P[1])]
        region = pocket_faces(T, P, c0) if check_two_pass else None
        intro(c0, dep)
        emit((P[0], P[1], c0)); stats['tcfaces'] += 1
        wb = ['0']; nintro = 1
        pi, c, prev, ones = 1, c0, P[0], 0
        path, occ, j = [c0], [0], 0
        walk = [c0]                       # occurrence sequence (two-pass check)
        pos = {c0: 0}
        pockets = []
        mop.clear()
        while not (pi == k and c == c0):
            p = P[pi % k]
            x = other(T, p, c, prev)
            assert fk((p, c, x)) not in used
            sctx.append(M.sym_ctx(p, c, ones, pi == k, len(path)))
            if pi < k and x == P[(pi + 1) % k]:
                emit((p, c, x)); stats['tcfaces'] += 1
                syms.append('0'); prev = p; pi += 1; ones = 0; wb.append('0')
                continue
            emit((p, c, x)); stats['tcfaces'] += 1
            ones += 1; j += 1; walk.append(x); wb.append('1')
            if x in pos:
                s = pos[x]
                syms.append(('R', len(path) - 1 - s)); stats['Z'] += 1; mop.append(('R', len(path) - 1 - s))
                loop, locc = path[s:], occ[s:]
                for v in path[s + 1:]: del pos[v]
                path, occ = path[:s + 1], occ[:s + 1]
                seal(loop, locc, pockets)
                occ[s] = j                # the walk now leaves x from its new occurrence
            else:
                intro(x, dep); nintro += 1
                syms.append('N'); mop.append('N'); path.append(x); occ.append(j); pos[x] = len(path) - 1
            prev, c = c, x
        assert path == [c0]
        pockets.sort(key=lambda t: t[0])
        if check_two_pass:
            two_pass_log.append((reference_two_pass(T, used, region, walk, None, set(walk)),
                                 [(vs[0], frozenset(vs)) for _, vs, _ in pockets]))
        tcrec.append((k, ''.join(wb), len(pockets), nintro, tuple(mop), list(P), dep))
        queue.extend((vs, left, dep + 1) for _, vs, left in pockets)

    assert len(label) == len({v for f in faces for v in f}), "vertex not covered"
    assert len(used) == len(faces), "face not covered"
    code = dict(tcrec=tcrec, root_deg=len(seq), syms=syms, parens=parens, cells=cellbits,
                label=label, depth=depth, stats=stats, sctx=sctx, pctx=pctx,
                ctx=M.ctx, edge_order=M.edges, two_pass=two_pass_log)
    if H is not None:
        code['flags'] = [1 if e in H else 0 for e in M.edges]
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


def reference_two_pass(T, used, region, walk, _unused, childverts):
    """Pass 1: K = region minus TC faces, split at Z (edge-components) and Y chords.
       Pass 2: walk the occurrences in order; at each, sweep its child-facing sector
       starting at the out-edge; record pockets in order of first encounter."""
    if region is None:                                   # root: everything not yet used
        region = {f for f in (frozenset((a, b, T[(a, b)])) for (a, b) in T)}
    K = {f for f in region if f not in used or not (f & childverts) == f or True}
    K = {f for f in region if f not in TCF(used, region, childverts)}
    # cells: components of K across edges that are neither K-boundary nor Y chords
    def is_chord_or_bd(u, v, f):
        (w,) = f - {u, v}
        g = frozenset((u, v, other(T, u, v, w)))
        if g not in K: return True
        return u in childverts and v in childverts      # Y chord (both ends on frontier)
    cell_of, cells = {}, []
    for f in K:
        if f in cell_of: continue
        comp, st = {f}, [f]
        while st:
            g = st.pop()
            for u, v in itertools.combinations(g, 2):
                if is_chord_or_bd(u, v, g): continue
                (w,) = g - {u, v}
                h = frozenset((u, v, other(T, u, v, w)))
                if h not in comp: comp.add(h); st.append(h)
        idx = len(cells); cells.append(comp)
        for g in comp: cell_of[g] = idx
    interior = [({v for g in comp for v in g} - childverts) for comp in cells]
    pocket = [bool(interior[i]) for i in range(len(cells))]
    # Pass 2
    order = []
    m = len(walk)
    for jx in range(m):
        v, u = walk[jx], walk[(jx + 1) % m]
        a, b = T[(v, u)], T[(u, v)]
        start = [y for y in (a, b) if frozenset((v, u, y)) in K]
        if not start: continue
        y = start[0]; prevn = u
        while True:
            f = frozenset((v, prevn, y))
            if f not in K: break
            ci = cell_of[f]
            if pocket[ci] and ci not in [o for o, _ in order]: order.append((ci, v))
            prevn, y = y, other(T, v, y, prevn)
    assert len(order) == sum(pocket), "pass 2 missed a pocket"
    return [(v, frozenset({x for g in cells[ci] for x in g} & childverts)) for ci, v in order]


def TCF(used, region, childverts):
    """faces of the current TC inside region: used faces touching... (all used faces in region)"""
    return {f for f in region if f in used}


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
