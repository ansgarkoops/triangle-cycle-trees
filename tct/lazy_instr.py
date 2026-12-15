# lazy_instr.py  version 2.0  (2026-12-13: every TC runs CCW around its parentside, as in lazy.py 2.0)
"""Lazy-Y variant of the TCT coder.

The parent no longer dissects a sealed loop.  The whole Z-region (simple lining,
possibly with chords, possibly without interior vertices) is handed to ONE child
region.  The child's traversal meets each chord exactly once, at the moment the
current fan reaches it:
    J(d)  : the face (p, c, p_{i+d}) with d >= 2 -- p jumps over a chord; the skipped
            polygon (p_i .. p_{i+d}) becomes a sibling region at the same depth.
At the start of a region one symbol says whether F0's third vertex is interior:
    I     : normal TC, c0 is a new vertex
    T(m)  : F0 = (p0, p1, p_m) is a face with three lining vertices; the two polygons
            it cuts off are sibling regions (a terminal triangle is T with nothing left).
Everything else (0, N, R(s), active path, Z-loops, depth = distance) is unchanged.
"""
from collections import deque, Counter
from tct import third_map, other, Model, child_lining


def encode_lazy_instr(faces, r, v0):
    T = third_map(faces); fk = frozenset
    M = Model(); used = set(); label, depth = {}, {}
    syms, sctx, stats = [], [], Counter()

    region_faces = [[]]; region_meta = []; region_lin = []
    def emit(f): M.face(f); used.add(fk(f)); region_faces[-1].append(fk(f))

    region_intro = {}
    def intro(v, dep):
        assert v not in label; label[v] = len(label); depth[v] = dep; region_intro[v] = len(region_meta) - 1

    intro(r, 0)
    seq = [v0]
    while T[(r, seq[-1])] != v0: seq.append(T[(r, seq[-1])])
    for v in seq: intro(v, 1)
    for i in range(len(seq)): emit((r, seq[i], seq[(i + 1) % len(seq)]))
    left_root = fk((seq[0], seq[1], T[(seq[0], seq[1])])) not in used
    queue = deque()
    # region = (lining P, side, depth); side: the region's face on edge P0-P1 is T[(P0,P1)]
    if len(seq) >= 3: queue.append((child_lining(seq), not left_root, 2))

    while queue:
        P, side, dep = queue.popleft()
        region_faces.append([]); region_meta.append((dep, len(syms))); region_lin.append(list(P))
        k = len(P); stats['regions'] += 1
        y = T[(P[1], P[0])]                    # the region lies to the right of P0 -> P1
        assert fk((P[0], P[1], y)) not in used, 'region not on the right of the lining'
        pos_l = {v: i for i, v in enumerate(P)}
        deferred = []
        sctx.append(('start', min(k, 6), k))
        if y in pos_l:                                   # F0 has three lining vertices
            m = pos_l[y]; syms.append(('T', m)); stats['T'] += 1
            stats['case:lazy T (region starts with an ear/chord face)'] += 1
            if m >= 3 and k - m >= 2: stats['case:lazy T splitting off two regions'] += 1
            if k == 3: stats['case:lazy T = terminal triangle'] += 1
            emit((P[0], P[1], y))
            if m >= 3: deferred.append(P[1:m + 1])
            if k - m >= 2: deferred.append(P[m:] + [P[0]])
            for D in reversed(deferred): queue.appendleft((D, side, dep))
            continue
        syms.append('I'); stats['tc'] += 1
        c0 = y; intro(c0, dep); emit((P[0], P[1], c0))
        pi, c, prev, ones = 1, c0, P[0], 0
        path, occ, j, pos = [c0], [0], 0, {c0: 0}
        loops = []
        while not (pi == k and c == c0):
            p = P[pi % k]
            x = other(T, p, c, prev)
            assert fk((p, c, x)) not in used
            sctx.append(M.sym_ctx(p, c, ones, pi == k, len(path)) + (k - pi,))
            emit((p, c, x))
            if x in pos_l and x != c0:
                tgt = pos_l[x] if pos_l[x] != 0 else k
                assert tgt > pi, "chord to a passed lining vertex"
                d = tgt - pi
                if d == 1: syms.append('0')
                else:
                    syms.append(('J', d)); stats['J'] += 1
                    stats['case:lazy J (chord jump)'] += 1
                    if tgt == k: stats['case:lazy J to p0'] += 1
                    deferred.append(P[pi:tgt + 1] if tgt < k else P[pi:] + [P[0]])
                prev = p; pi = tgt; ones = 0
                continue
            ones += 1; j += 1
            if x in pos:
                s = pos[x]; syms.append(('R', len(path) - 1 - s)); stats['Z'] += 1
                loop, locc = path[s:], occ[s:]
                for v in path[s + 1:]: del pos[v]
                path, occ = path[:s + 1], occ[:s + 1]
                if len(loop) >= 3:
                    lf = fk((loop[0], loop[1], T[(loop[0], loop[1])])) not in used
                    loops.append((locc[0], child_lining(loop), lf))
                occ[s] = j
            else:
                intro(x, dep); syms.append('N'); path.append(x); occ.append(j); pos[x] = len(path) - 1
            prev, c = c, x
        assert path == [c0]
        # siblings first (same depth), then the children of this region in discovery order
        for D in reversed(deferred): queue.appendleft((D, side, dep))
        loops.sort(key=lambda t: t[0])
        queue.extend((L, not lf, dep + 1) for _, L, lf in loops)

    assert len(label) == len({v for f in faces for v in f}), "vertex not covered"
    assert len(used) == len({fk(f) for f in faces}), "face not covered"
    return dict(root_deg=len(seq), syms=syms, sctx=sctx, label=label, depth=depth,
                stats=stats, ctx=M.ctx, regions=[frozenset(x) for x in region_faces], region_meta=region_meta, region_lin=region_lin, region_intro=region_intro)


def _unused_decode(code):
    syms = iter(code['syms']); M = Model(); faces = []; nv = [0]
    def emit(f): M.face(f); faces.append(f)
    def new(): nv[0] += 1; return nv[0] - 1
    r = new(); seq = [new() for _ in range(code['root_deg'])]
    for i in range(len(seq)): emit((r, seq[i], seq[(i + 1) % len(seq)]))
    queue = deque()
    if len(seq) >= 3: queue.append((child_lining(seq), 2))
    while queue:
        P, dep = queue.popleft(); k = len(P); deferred = []
        t = next(syms)
        if t != 'I':
            m = t[1]; emit((P[0], P[1], P[m]))
            if m >= 3: deferred.append(P[1:m + 1])
            if k - m >= 2: deferred.append(P[m:] + [P[0]])
            for D in reversed(deferred): queue.appendleft((D, dep))
            continue
        c0 = new(); emit((P[0], P[1], c0))
        pi, c, ones = 1, c0, 0; path, occ, j = [c0], [0], 0; loops = []
        while not (pi == k and c == c0):
            p = P[pi % k]
            M.sym_ctx(p, c, ones, pi == k, len(path))
            t = next(syms)
            if t == '0' or (isinstance(t, tuple) and t[0] == 'J'):
                d = 1 if t == '0' else t[1]; tgt = pi + d
                emit((p, c, P[tgt % k]))
                if d >= 2: deferred.append(P[pi:tgt + 1] if tgt < k else P[pi:] + [P[0]])
                pi = tgt; ones = 0; continue
            ones += 1; j += 1
            if t == 'N':
                x = new(); emit((p, c, x)); path.append(x); occ.append(j)
            else:
                s = len(path) - 1 - t[1]; x = path[s]; emit((p, c, x))
                loop, locc = path[s:], occ[s:]; path, occ = path[:s + 1], occ[:s + 1]
                if len(loop) >= 3: loops.append((locc[0], child_lining(loop)))
                occ[s] = j
            c = x
        for D in reversed(deferred): queue.appendleft((D, dep))
        loops.sort(key=lambda t: t[0])
        queue.extend((L, dep + 1) for _, L in loops)
    decode_lazy.ctx = M.ctx
    return faces
