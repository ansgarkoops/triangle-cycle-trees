# tct_tree.py  version 2.0  (2026-12-02: every TC runs CCW around its parentside)
"""TCT in tree form: every Triangle-cycle T is stored as its relation MOP M(T), walked as one tree.

    from tct_tree import encode_tree, decode_tree, check
    code = encode_tree(faces, r, v0)        # faces: CCW triangles of a sphere triangulation
    faces2 = decode_tree(code)              # same graph, vertices relabelled 0, 1, 2, ...
    check(faces, r, v0)                     # encode, decode, compare face sets (raises on mismatch)

Layers are found exactly as in tct.py (same TC traversal, same sealed loops, same Y-dissections).
What changes is how each TC is written down.

M(T), the relation MOP of a TC
  polygon   the occurrences 0..m-1 of the childside walk, in walk order (A-edges between neighbours)
  Z         consecutive occurrences of the same vertex
  Y         the chords of each sealed loop; a loop vertex is represented by its LATEST occurrence
            (the loop's own first vertex x by its earlier occurrence, its closing one gives the Z)
  X         everything else, all forced: where a loop vertex has more than one occurrence, X fans from
            the previous loop vertex to its later occurrences; a loop of length >= 3 gets the X from its
            last vertex back to x; a pocket of lining >= 4 is fanned from its first corner.
            If the walk's start vertex c0 occurs 4 or more times, its occurrences close up into a ring
            of Z's; that ring is fanned by Z's from occurrence 0
  Every face of M(T) with a Z side is degenerate (no graph face); every other face is a cell:
  0 = terminal face of G, 1 = triangular pocket (B), 2 = part of a larger pocket (C).

Stored per TC (code['tcs'], in BFS order of the TC tree; the root TC first)
  head    'M' (m >= 3, records follow), 'D' (m = 2, doubled edge), 'W' (m = 1, wheel); root: always 'M'
  recs    one record per face of M(T), preorder from the gate edge (occurrence 0, occurrence 1),
          first branch first:
              shape   'E' leaf, 'L' / 'R' one branch continues (first / second side), 'S' fork
              rels    one of 'X', 'Y', 'Z' per continuing side (E: none, L/R: one, S: two)
              cell    0 / 1 / 2 as above, only if none of the face's three sides is a Z
          The list is self-delimiting (a tree in preorder), so m = len(recs) + 2.
  counts  fan sizes: lining edges spanned at each occurrence (TC '0'-faces, the first face F0 not
          counted), in walk order. Occurrence 0 is split: its count is the part before the walk
          leaves c0; the part after the walk has closed back to c0 is not stored, since all counts
          add up to k - 1 (k = lining length). Root and wheels (m = 1): no counts.
          In the bit stream the counts are sent as one decision per TC face, 'lining face' or 'step',
          in walk order; decisions forced by k and m are not sent.

decode_tree(code) and the bit-stream coder (tct_code.py) share one driver, run(): the encoder
walks exactly the decoder's path, so both sides always compute the same contexts (CONTEXTS).

Every face of M(T) introduces exactly one occurrence (its apex), so a record is the place of one
occurrence: the TC (node of the TC tree) plus the preorder index is a coordinate for it.
"""
from collections import deque, defaultdict
from tct import third_map, other, dissection_cells, child_lining

SHAPE = {(False, False): 'E', (True, False): 'L', (False, True): 'R', (True, True): 'S'}
UNSHAPE = {v: k for k, v in SHAPE.items()}
CELL = {'T': 0, 'B': 1, 'C': 2}


# ------------------------------------------------------------------ M(T) from the encoder's loops
def mop_of(walk, loops):
    """walk: vertex per occurrence (length m >= 3). loops: (loop, reps, j, chords, cells) with reps the
    occurrence of each loop vertex, j the sealing occurrence (None for the root), cells as
    (loop-index tuple, kind). Returns (diag {(i,k): rel}, cellmap {sorted occurrence triple: 0/1/2})."""
    m = len(walk)
    occs = defaultdict(list)
    for i, v in enumerate(walk): occs[v].append(i)
    diag, cellmap = {}, {}

    def add(i, k, rel):
        i, k = i % m, k % m
        if i == k or (k - i) % m in (1, m - 1): return
        key = (min(i, k), max(i, k))
        assert diag.get(key, rel) == rel, ('relation clash', key, diag[key], rel)
        diag[key] = rel

    for loop, oc, j, chords, cells in loops:
        L = len(loop)
        for i in range(L - 1):                       # later occurrences of loop[i+1]: X fan from oc[i]
            for q in occs[loop[i + 1]]:
                if oc[i] + 1 < q <= oc[i + 1]: add(oc[i], q, 'X')
        if j is not None and j % m != oc[0]:
            add(oc[0], j, 'Z')
            if L >= 3: add(oc[L - 1], oc[0], 'X')
        for a, b in chords: add(oc[a], oc[b], 'Y')
        for c, kind in cells:
            q = [oc[i] for i in c]
            if kind == 'C':
                for t in range(2, len(q) - 1): add(q[0], q[t], 'X')
                for t in range(1, len(q) - 1): cellmap[tuple(sorted((q[0], q[t], q[t + 1])))] = 2
            else:
                cellmap[tuple(sorted(q))] = CELL[kind]
    o0 = occs[walk[0]]                               # ring of Z's at c0: fan it from occurrence 0
    for t in range(2, len(o0) - 1): add(0, o0[t], 'Z')
    assert len(diag) == m - 3, ('not a triangulation', len(diag), m - 3)
    return diag, cellmap


def preorder(m, diag, cellmap):
    """Records of M(T) in preorder from the gate (0, 1); also the apex occurrence of each record."""
    nb = defaultdict(list)
    for i, k in diag: nb[i].append(k); nb[k].append(i)
    offs = {}
    for i in range(m):
        offs[i] = sorted([(x - i) % m for x in nb[i]] + [1, m - 1])

    def rel(i, k):
        return 'A' if (k - i) % m in (1, m - 1) else diag[(min(i, k), max(i, k))]

    recs, apex = [], []
    stack = [(0, 1, 'A')]                            # (a, b, relation of the gate edge); region b..a
    while stack:
        a, b, g = stack.pop()
        lim = (a - b) % m
        c = (b + max(o for o in offs[b] if o < lim)) % m
        r1, r2 = rel(b, c), rel(c, a)
        e1, e2 = r1 != 'A', r2 != 'A'
        cell = None
        if 'Z' not in (g, r1, r2):
            cell = cellmap.pop(tuple(sorted((a, b, c))))
        recs.append((SHAPE[(e1, e2)], [r for r in (r1, r2) if r != 'A'], cell))
        apex.append(c)
        if e2: stack.append((a, c, r2))
        if e1: stack.append((c, b, r1))
    assert not cellmap, 'cell not met by the traversal'
    return recs, apex


# ------------------------------------------------------------------ encoder
def encode_tree(faces, r, v0):
    T = third_map(faces)
    fk = frozenset
    used, label, tcs = set(), {}, []

    def emit(f): used.add(fk(f))

    def intro(v):
        assert v not in label, 'vertex introduced twice'
        label[v] = len(label)

    def seal(loop, locc, j, rec, pockets):
        L = len(loop)
        chords, cells = set(), []
        if L >= 3:
            idx = {v: i for i, v in enumerate(loop)}
            left = fk((loop[0], loop[1], T[(loop[0], loop[1])])) not in used
            for i, g in enumerate(loop):
                nxt, prv = loop[(i + 1) % L], loop[i - 1]
                w = T[(g, nxt)] if left else T[(nxt, g)]
                u = nxt
                while w != prv:
                    if w in idx: chords.add(tuple(sorted((i, idx[w]))))
                    u, w = w, other(T, g, w, u)
            for c in dissection_cells(L, chords):
                vs = [loop[i] for i in c]
                y = T[(vs[0], vs[1])] if left else T[(vs[1], vs[0])]
                if len(c) == 3 and y == vs[2]:
                    kind = 'T'; emit(tuple(vs))
                else:
                    kind = 'B' if len(c) == 3 else 'C'
                    pockets.append((tuple(locc[i] for i in c), vs, left))
                cells.append((tuple(c), kind))
        rec.append((list(loop), list(locc), j, sorted(chords), cells))

    def write(walk, rec, zc, root=False):
        m = len(walk)
        t = dict(head='M' if m >= 3 else 'D' if m == 2 else 'W', recs=[], counts=[], m=m,
                 walk=[label[v] for v in walk])
        apex = []
        if m >= 3:
            diag, cellmap = mop_of(walk, rec)
            t['recs'], apex = preorder(m, diag, cellmap)
        if not root and m >= 2:
            t['counts'] = list(zc)
        tcs.append(t)

    # root TC: the star of r, its link is the walk (one loop, no Z)
    intro(r)
    seq = [v0]
    while T[(r, seq[-1])] != v0: seq.append(T[(r, seq[-1])])
    for v in seq: intro(v)
    for i in range(len(seq)): emit((r, seq[i], seq[(i + 1) % len(seq)]))
    rec, rp = [], []
    seal(seq, list(range(len(seq))), None, rec, rp)
    write(seq, rec, None, root=True)
    rp.sort(key=lambda t: t[0])
    queue = deque((vs, left) for _, vs, left in rp)

    while queue:
        vs, left = queue.popleft()
        P = child_lining(vs); k = len(P)
        c0 = T[(P[1], P[0])]                   # every TC runs CCW around its parentside: pocket right of P0 -> P1
        intro(c0); emit((P[0], P[1], c0))
        pi, c, prev = 1, c0, P[0]
        path, occ, j, pos = [c0], [0], 0, {c0: 0}
        walk, zc, rec, pockets = [c0], [0], [], []
        while not (pi == k and c == c0):
            p = P[pi % k]
            x = other(T, p, c, prev)
            emit((p, c, x))
            if pi < k and x == P[(pi + 1) % k]:      # lining face ('0' in tct.py)
                zc[j] += 1; prev = p; pi += 1
                continue
            j += 1                                   # walk face: one step of the childside walk
            if x in pos:
                s = pos[x]
                loop, locc = path[s:], occ[s:]
                for v in path[s + 1:]: del pos[v]
                path, occ = path[:s + 1], occ[:s + 1]
                seal(loop, locc, j, rec, pockets)
                occ[s] = j
            else:
                intro(x); path.append(x); occ.append(j); pos[x] = len(path) - 1
            walk.append(x); zc.append(0)
            prev, c = c, x
        assert path == [c0]
        zend = 0
        if len(walk) > 1: walk.pop(); zend = zc.pop()  # the closing return is occurrence 0 again
        assert sum(zc) + zend == k - 1
        write(walk, rec, zc)
        pockets.sort(key=lambda t: t[0])
        queue.extend((vs, left) for _, vs, left in pockets)

    nverts = len({v for f in faces for v in f})
    assert len(label) == nverts, 'vertex not covered'
    assert len(used) == len({fk(f) for f in faces}), 'face not covered'
    return dict(tcs=tcs, label=label, n=nverts)


# ------------------------------------------------------------------ decoder: one driver for both sides
ALPHA = dict(head=('M', 'D', 'W'), shape=('E', 'L', 'R', 'S'), rel=('X', 'Y', 'Z'), cell=(0, 1, 2), lin=(0, 1))


def _cap(x, c): return x if x < c else c


# Contexts: functions of what the decoder already knows. Each returns a hashable key.
CONTEXTS = dict(
    head=lambda k: _cap(k, 6),
    # shape: relation of the gate edge, parent's shape, which side of the parent, grandparent's shape
    shape=lambda g, ps, info: (g, ps, info['side'], info['gps']),
    rel1=lambda shape, g, info: (1, shape, g, info['side']),
    rel2=lambda shape, g, r1, info: (2, shape, g, r1, info['side']),
    cell=lambda g, r1, r2, info: tuple(sorted((g, r1, r2))),
    # lining face or step: known degree of the lining vertex, steps since the last lining face,
    # whether this occurrence has a diagonal in M(T), lining edges left per step left (0..4)
    lin=lambda s: (_cap(s['deg_p'], 9), _cap(s['ones'], 3), s['mdeg'] > 0,
                   min(4, (4 * s['left']) // max(s['steps'], 1))),
)


def _build(nodes):
    """Preorder nodes -> m, faces (per node), diag, apex (per node), find (C-pocket groups)."""
    m = len(nodes) + 2
    size = [1] * len(nodes)
    for i in range(len(nodes) - 1, -1, -1):          # preorder: children come after their parent
        for ch in nodes[i][3:5]:
            if ch is not None: size[i] += size[ch]
    faces, diag, apex = [None] * len(nodes), {}, [None] * len(nodes)
    groups = list(range(len(nodes)))

    def find(x):
        while groups[x] != x: groups[x] = groups[groups[x]]; x = groups[x]
        return x
    stack = [(0, m, 1)]                              # node, a, b (unwrapped: b < c < a, a = m is 0)
    while stack:
        i, a, b = stack.pop()
        shape, (r1, r2), cell, c1, c2 = nodes[i][:5]
        c = b + 1 + (size[c1] if c1 is not None else 0)
        apex[i] = c
        faces[i] = (a % m, b, c, cell)
        if c1 is not None:
            diag[(b, c)] = r1; stack.append((c1, c, b))
            if cell == 2 and nodes[c1][2] == 2 and r1 == 'X': groups[find(c1)] = find(i)
        if c2 is not None:
            diag[(c, a % m)] = r2; stack.append((c2, a, c))
            if cell == 2 and nodes[c2][2] == 2 and r2 == 'X': groups[find(c2)] = find(i)
    return m, faces, diag, apex, find


def run(code=None, coder=None, decoding=False, ctx=None):
    """Rebuild the triangulation, as a list of faces, either from an encode_tree() dict (code) or,
    with decoding=True, symbol by symbol from coder.get(kind, context). With a dict and a coder,
    every symbol is also written with coder.put(kind, context, value): the encoder walks exactly the
    decoder's path, so both sides always see the same contexts."""
    C = dict(CONTEXTS, **(ctx or {}))
    out, nb, nv = [], defaultdict(set), [0]

    def face(f):
        out.append(f)
        a, b, c = f
        nb[a] |= {b, c}; nb[b] |= {a, c}; nb[c] |= {a, b}

    def new():
        nv[0] += 1; return nv[0] - 1

    def sym(kind, key, value):
        if decoding: return coder.get(kind, key)
        if coder is not None: coder.put(kind, key, value)
        return value

    def records(t, info):
        src = iter(t['recs']) if t is not None else None
        nodes, stack = [], [(None, 0, 'A', '-')]
        while stack:
            parent, side, g, ps = stack.pop()
            info['side'] = side; info['ps'] = ps
            info['gps'] = nodes[nodes[parent][5]][0] if parent is not None and nodes[parent][5] is not None else '-'
            info['grel'] = nodes[parent][1] if parent is not None else ('A', 'A')
            rec = next(src) if src else (None, None, None)
            shape = sym('shape', C['shape'](g, ps, info), rec[0])
            e1, e2 = UNSHAPE[shape]
            rr = list(rec[1]) if src else None
            r1 = sym('rel', C['rel1'](shape, g, info), rr.pop(0) if src else None) if e1 else 'A'
            r2 = sym('rel', C['rel2'](shape, g, r1, info), rr.pop(0) if src else None) if e2 else 'A'
            cell = None
            if 'Z' not in (g, r1, r2):
                cell = sym('cell', C['cell'](g, r1, r2, info), rec[2])
            elif src: assert rec[2] is None
            nodes.append([shape, (r1, r2), cell, None, None, parent])
            me = len(nodes) - 1
            if parent is not None: nodes[parent][3 + side] = me
            if e2: stack.append((me, 1, r2, shape))
            if e1: stack.append((me, 0, r1, shape))
        if src: assert next(src, None) is None
        return _build(nodes)

    def walk_ids(m, diag):
        parent = list(range(m))

        def f(x):
            while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
            return x
        for (i, k), rel in diag.items():
            if rel == 'Z': parent[f(i)] = f(k)
        ids, seen = [], {}
        for o in range(m):
            root = f(o)
            if root not in seen: seen[root] = new()
            ids.append(seen[root])
        return ids

    def cells(m, faces, find, ids):
        groups = defaultdict(set)
        for i, (a, b, c, cell) in enumerate(faces):     # i = preorder index of the record
            if cell == 0: face((ids[a], ids[b], ids[c % m]))
            elif cell == 1: groups[('B', i)] |= {a, b, c % m}
            elif cell == 2: groups[('C', find(i))] |= {a, b, c % m}
        return [[ids[o] for o in key] for key in sorted(tuple(sorted(s)) for s in groups.values())]

    tcs = iter(code['tcs']) if code is not None else None
    # ---- root: the star of r around its link (walk = link, one loop, no Z)
    t = next(tcs) if tcs else None
    m, faces, diag, apex, find = records(t, dict(root=True, k=0))
    r = new()
    ids = walk_ids(m, diag)
    for i in range(m): face((r, ids[i], ids[(i + 1) % m]))
    queue = deque(cells(m, faces, find, ids))
    # ---- every pocket: one child TC
    while queue:
        P = child_lining(queue.popleft()); k = len(P)
        t = next(tcs) if tcs else None
        head = sym('head', C['head'](k), t['head'] if t else None)
        if head == 'M':
            m, faces, diag, apex, find = records(t, dict(root=False, k=k))
        else:
            m, faces, diag = (1 if head == 'W' else 2), [], {}
        ids = walk_ids(m, diag)
        mdeg = [0] * m
        for i, j in diag: mdeg[i] += 1; mdeg[j] += 1
        zc = t['counts'] if t else None
        face((P[0], P[1], ids[0]))                   # F0
        pi, ones = 1, 0
        for i in range(m):                           # at occurrence i: lining faces, then one step
            here = 0
            while pi < k:
                if m == 1:
                    lin = 1                              # wheel: everything is a lining face
                else:
                    st = dict(deg_p=len(nb[P[pi]]), deg_c=len(nb[ids[i]]), ones=ones, mdeg=mdeg[i],
                              here=here, left=k - pi, steps=m - i, first=(i == 0))
                    lin = sym('lin', C['lin'](st), (1 if here < zc[i] else 0) if t else None)
                if not lin: break
                face((P[pi], ids[i], P[(pi + 1) % k])); pi += 1; here += 1; ones = 0
            if m >= 2:
                face((P[pi % k], ids[i], ids[(i + 1) % m])); ones += 1
        if t and m >= 2: assert k - pi == k - 1 - sum(zc)
        while pi < k:                                # after the walk has closed: the rest of c0's fan
            face((P[pi], ids[0], P[(pi + 1) % k])); pi += 1
        if m >= 3: queue.extend(cells(m, faces, find, ids))
    if tcs: assert next(tcs, None) is None
    return out


def decode_tree(code):
    return run(code)


def check(faces, r, v0):
    code = encode_tree(faces, r, v0)
    got = {frozenset(f) for f in decode_tree(code)}
    lab = code['label']
    want = {frozenset(lab[v] for v in f) for f in faces}
    assert got == want, 'decoded graph differs'
    assert len(got) == len(faces)
    return code
