"""lazy2: the lazy-Y Triangle-Cycle Tree coder with a peeling-style symbol design.

Decomposition (unchanged essence): root TC = star of r; every further TC is the ring of
faces lining a region; regions are processed breadth-first (siblings cut off by a chord are
processed at the same depth, right after their region); depth = BFS distance from r.

ONE traversal routine serves encoder and decoder.  It works on decoder labels only
(0, 1, 2, ... in order of creation) and keeps the decoder-known state.  The single
difference between encoding and decoding is where the next symbol comes from:
  encoding : an oracle looks the unexplored face on the current edge up in the real graph,
  decoding : the model returns it.
Hence every context the model uses is computed from decoder state by construction; the tests
additionally compare the full context trace of both runs and decode from real bytes.

Symbols (one per face):
  region start, lining P (k vertices):  'I'  (new vertex c0 on edge P0P1)   or   ('T', m)
  ring step on edge (p, c), p = P[pi], c = end of the active path:
     ('N',)    new childside vertex
     ('L', d)  third vertex is the lining vertex P[pi+d], d = 1 .. rem   (d = 1 is the old '0',
               d >= 2 the old J(d); the skipped polygon becomes a sibling region)
     ('P', q)  third vertex is the q-th admissible path vertex path[b-q], q = 1 .. b
               (the old R; path vertices of index >= b are already adjacent to p and are
               therefore excluded -- asserted in the encoder)
"""
from collections import deque
from tct import third_map, child_lining


class State:
    """decoder-known state handed to the model (labels are decoder labels)"""
    __slots__ = ('deg', 'fc', 'P', 'k', 'pi', 'rem', 'path', 'b', 'ones', 'zc', 'p', 'c', 'h1', 'h2',
                 'dep', 'origin', 'nreg', 'steps', 'kids', 'hh', 'nb')


def tct_run(model, faces=None, r=None, v0=None):
    """encode (faces given) or decode (faces None).  Returns dict(faces, depth, real, stats)."""
    enc = faces is not None
    nb = []; deg = []; fc = []; out = []; depth = []
    real = []; lab = {}; used = set()
    if enc: T = third_map(faces)
    S = State(); S.deg = deg; S.fc = fc; S.nb = nb; S.hh = 0

    def new(dep, rv=None):
        v = len(deg); nb.append(set()); deg.append(0); fc.append(0); depth.append(dep)
        if enc:
            assert rv not in lab, "vertex introduced twice"
            lab[rv] = v; real.append(rv)
        return v

    def emit(a, b, c):
        out.append((a, b, c))
        for u, v in ((a, b), (b, c), (c, a)):
            if v not in nb[u]:
                nb[u].add(v); nb[v].add(u); deg[u] += 1; deg[v] += 1
        fc[a] += 1; fc[b] += 1; fc[c] += 1
        if enc:
            f = frozenset((real[a], real[b], real[c]))
            assert f not in used, "face emitted twice"
            used.add(f)

    def third(u, v):
        """real third vertex of the unexplored face on the edge (u, v) (encoder oracle)"""
        ru, rv = real[u], real[v]
        y1, y2 = T[(ru, rv)], T[(rv, ru)]
        f1 = frozenset((ru, rv, y1)) in used; f2 = frozenset((ru, rv, y2)) in used
        assert f1 != f2, "edge must have exactly one explored side"
        return y2 if f1 else y1

    # ---------------- root TC
    if enc:
        rseq = [v0]
        while T[(r, rseq[-1])] != v0: rseq.append(T[(r, rseq[-1])])
        rd = model.root(len(rseq))
    else:
        rd = model.root(None)
    R = new(0, r if enc else None)
    seq = [new(1, rseq[i] if enc else None) for i in range(rd)]
    for i in range(rd): emit(R, seq[i], seq[(i + 1) % rd])
    queue = deque()
    queue.append((child_lining(seq), 2, 0))
    nreg = 0

    while queue:
        P, dep, origin = queue.popleft(); k = len(P); nreg += 1
        pos_l = {v: i for i, v in enumerate(P)}
        S.P = P; S.k = k; S.dep = dep; S.origin = origin; S.nreg = nreg
        sym = None
        if enc:
            y = third(P[0], P[1])
            if y in lab:
                assert lab[y] in pos_l, "start face reaches a non-lining vertex"
                sym = ('T', pos_l[lab[y]])
            else: sym = 'I'
        sym = model.start(S, sym)
        deferred = []
        if sym != 'I':
            m = sym[1]; assert 2 <= m <= k - 1
            emit(P[0], P[1], P[m])
            if m >= 3: deferred.append((P[1:m + 1], dep, 2))
            if k - m >= 2: deferred.append((P[m:] + [P[0]], dep, 3))
            for D in reversed(deferred): queue.appendleft(D)
            continue
        c0 = new(dep, y if enc else None); emit(P[0], P[1], c0)
        pi, c = 1, c0
        path, occ, j = [c0], [0], 0
        loops = []
        S.path = path; S.b = 0; S.ones = 0; S.zc = 0; S.h1 = 0; S.h2 = 0; S.steps = 0; S.kids = 0
        S.hh = (S.hh << 3) & 0xffffff
        while not (pi == k and c == c0):
            p = P[pi % k]
            S.pi = pi; S.rem = k - pi; S.p = p; S.c = c
            sym = None
            if enc:
                x = third(p, c)
                if x not in lab: sym = ('N',)
                else:
                    xl = lab[x]
                    if xl in pos_l:
                        tgt = pos_l[xl] if pos_l[xl] != 0 else k
                        assert tgt > pi, "chord to a passed lining vertex"
                        sym = ('L', tgt - pi)
                    else:
                        s = pos_of(path, xl)
                        assert s < S.b, "return to a path vertex already adjacent to p (excluded)"
                        sym = ('P', S.b - s)
            sym = model.peel(S, sym)
            t = sym[0]
            S.steps += 1
            if t == 'L':
                d = sym[1]; tgt = pi + d; assert 1 <= d <= k - pi
                emit(p, c, P[tgt % k])
                if d >= 2: deferred.append((P[pi:tgt + 1] if tgt < k else P[pi:] + [P[0]], dep, 1))
                pi = tgt; S.b = len(path) - 1; S.ones = 0; S.zc += 1
                S.h2 = S.h1; S.h1 = 1 if d == 1 else 2; S.hh = ((S.hh << 3) | S.h1) & 0xffffff
                continue
            S.ones += 1; j += 1; S.zc = 0
            if t == 'N':
                x = new(dep, x if enc else None); emit(p, c, x); path.append(x); occ.append(j)
                S.h2 = S.h1; S.h1 = 3; S.hh = ((S.hh << 3) | 3) & 0xffffff
            else:
                q = sym[1]; assert 1 <= q <= S.b
                s = S.b - q; x = path[s]; emit(p, c, x)
                loop, locc = path[s:], occ[s:]
                del path[s + 1:]; del occ[s + 1:]
                if len(loop) >= 3: loops.append((locc[0], child_lining(loop))); S.kids += 1
                occ[s] = j; S.b = s
                S.h2 = S.h1; S.h1 = 4 if len(loop) == 2 else 5; S.hh = ((S.hh << 3) | S.h1) & 0xffffff
            c = x
        assert path == [c0]
        for D in reversed(deferred): queue.appendleft(D)
        loops.sort(key=lambda t: t[0])
        queue.extend((L, dep + 1, 0) for _, L in loops)

    if enc:
        assert len(lab) == len({v for f in faces for v in f}), "vertex not covered"
        assert len(used) == len(faces), "face not covered"
    return dict(faces=out, depth=depth, real=real, lab=lab, nreg=nreg)


def pos_of(path, x):
    for i in range(len(path) - 1, -1, -1):
        if path[i] == x: return i
    raise ValueError
