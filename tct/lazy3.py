"""lazy3: offset-free chord jumps (prototype for the worst-case question).

Same decomposition as lazy Y / lazy2 (layers of Triangle-cycles in a BFS tree, depth = BFS
distance), but no lining position is ever coded:

  * a chord jump emits 'J' (target inside the lining) or 'Jh' (target = the region's p0);
    the sibling polygon it cuts off is processed FIRST (depth-first, same depth), and the
    sibling's own closing step 'Lc' reveals where the jump lands;
  * a region whose first face has three lining vertices emits 'T' (no apex position); the
    polygon P1..Pm is processed first and its 'Lc' reveals m; the remainder P0,Pm..P(k-1)
    follows, rotated so that it starts at P0;
  * a region whose lining length is still unknown and turns out to be a single edge emits 'E'.

Every region lining is   [head] + base[start .. end]   with `end` possibly unknown; regions that
inherit an unknown end share it (a list cell), so whoever closes it reveals it to all.
Path returns keep their small unary offset q (sum of q <= number of path pushes <= n).
"""
import sys
from collections import deque
from tct import third_map, child_lining

sys.setrecursionlimit(1000000)


class Region:
    __slots__ = ('head', 'base', 'start', 'end', 'true_end', 'no_E')
    def __init__(self, head, base, start, end, true_end=None, no_E=False):
        self.head, self.base, self.start, self.end = head, base, start, end   # end: [None|int]
        self.true_end = true_end; self.no_E = no_E
    def hoff(self): return 1 if self.head is not None else 0
    def at(self, t):
        if self.head is not None:
            return self.head if t == 0 else self.base[self.start + t - 1]
        return self.base[self.start + t]
    def k(self, e): return self.hoff() + e - self.start + 1


def run(faces=None, r=None, v0=None, symbols=None):
    enc = faces is not None
    it = iter(symbols) if symbols is not None else None
    log, out, real, lab, depth = [], [], [], {}, []
    used = set(); nb = []
    if enc: T = third_map(faces)

    def new(dep, rv=None):
        v = len(nb); nb.append(set()); depth.append(dep)
        if enc: assert rv not in lab; lab[rv] = v; real.append(rv)
        return v

    def emit(a, b, c):
        out.append((a, b, c))
        for u, v in ((a, b), (b, c), (c, a)): nb[u].add(v); nb[v].add(u)
        if enc:
            f = frozenset((real[a], real[b], real[c])); assert f not in used; used.add(f)

    def third(u, v):
        ru, rv = real[u], real[v]; y1, y2 = T[(ru, rv)], T[(rv, ru)]
        f1 = frozenset((ru, rv, y1)) in used; f2 = frozenset((ru, rv, y2)) in used
        assert f1 != f2, "edge must have exactly one explored side"
        return y2 if f1 else y1

    def decide(kind, opts, truth, extra=()):
        assert opts, "no option"
        if enc:
            assert truth[0] in opts, (kind, truth, opts)
            coded = (truth[0],) if truth[0] in ('J', 'T') else truth   # no positions for J / T
            log.append((kind, tuple(opts)) + tuple(extra) + (coded,))
            return truth
        sym = next(it)
        log.append((kind, tuple(opts)) + tuple(extra) + (sym,))
        return sym

    # ---------------- root TC
    if enc:
        rseq = [v0]
        while T[(r, rseq[-1])] != v0: rseq.append(T[(r, rseq[-1])])
        d = len(rseq)
    else:
        d = next(it)
    log.append(('root', d))
    R = new(0, r if enc else None)
    seq = [new(1, rseq[i] if enc else None) for i in range(d)]
    for i in range(d): emit(R, seq[i], seq[(i + 1) % d])
    queue = deque()
    P = child_lining(seq); queue.append((Region(None, P, 0, [len(P) - 1], len(P) - 1), 2))

    def region(G, dep, children):
        """process one region completely (siblings depth-first); fills G.end if it was unknown"""
        known = G.end[0] is not None
        e_true = G.true_end if enc else None
        # ---- start symbol
        opts = ['I', 'T'] + (['E'] if not known and not G.no_E else [])
        if known and G.k(G.end[0]) == 2: return
        truth = None
        if enc:
            kt = G.k(e_true)
            if kt == 2: truth = ('E',)
            else:
                y = third(G.at(0), G.at(1))
                if y in lab:
                    lin = [G.at(t) for t in range(kt)]
                    m = lin.index(lab[y]); assert m >= 2; truth = ('T', m)
                else: truth = ('I',)
        s = decide('start', opts, truth)
        if s[0] == 'E':
            G.end[0] = G.start + (1 - G.hoff()); return
        if s[0] == 'T':
            # A = lining[1..m] (unknown end), then B = [P0] + lining[m..] sharing G's end
            A = Region(None, G.base, G.start + 1 - G.hoff(), [None])
            if enc: A.true_end = A.start + (s[1] - 1)
            region(A, dep, children)
            m = 1 + A.end[0] - A.start
            emit(G.at(0), G.at(1), G.at(m))
            Bq = Region(G.at(0), G.base, G.start + m - G.hoff(), G.end, e_true)
            region(Bq, dep, children)
            return
        # ---- ordinary TC
        p0, p1 = G.at(0), G.at(1)
        c0 = new(dep, third(p0, p1) if enc else None); emit(p0, p1, c0)
        lin_true = None
        if enc:
            kt = G.k(e_true); lin_true = {G.at(t): t for t in range(kt)}
        pi, c = 1, c0
        path, occ, j = [c0], [0], 0
        b = 0
        loops = []
        while True:
            kk = G.k(G.end[0]) if G.end[0] is not None else None
            if kk is not None and pi == kk and c == c0: break
            p = G.at(pi % kk) if kk is not None and pi == kk else G.at(pi)
            opts = ['N']
            if kk is None:
                opts += ['L', 'Lc', 'J', 'Jh']
            else:
                if pi < kk: opts.append('L')
                if pi + 2 <= kk - 1: opts.append('J')
                if pi <= kk - 2: opts.append('Jh')
            if b >= 1: opts.append('P')
            truth = None
            if enc:
                x = third(p, c)
                if x not in lab: truth = ('N',)
                else:
                    xl = lab[x]
                    if xl in lin_true and not (xl == c0):
                        tgt = lin_true[xl] if lin_true[xl] != 0 else G.k(e_true)
                        assert tgt > pi, "chord to a passed lining vertex"
                        if tgt == pi + 1:
                            truth = ('Lc',) if (kk is None and tgt == G.k(e_true)) else ('L',)
                        elif tgt == G.k(e_true): truth = ('Jh',)
                        else: truth = ('J', tgt)
                    else:
                        s_ = max(i for i in range(len(path)) if path[i] == xl)
                        assert s_ < b, "excluded return"
                        truth = ('P', b - s_)
            s = decide('ring', opts, truth, (b,))
            t = s[0]
            if t in ('L', 'Lc'):
                if t == 'Lc': G.end[0] = G.start + pi - G.hoff(); kk = pi + 1
                tgt = pi + 1
                x = G.at(tgt) if tgt < (kk if kk is not None else 10 ** 9) else G.at(0)
                emit(p, c, x); pi = tgt; b = len(path) - 1; continue
            if t == 'J':
                S = Region(None, G.base, G.start + pi - G.hoff(), [None], no_E=True)
                if enc: S.true_end = G.start + s[1] - G.hoff()
                region(S, dep, children)
                tgt = pi + (S.end[0] - S.start)
                emit(p, c, G.at(tgt)); pi = tgt; b = len(path) - 1; continue
            if t == 'Jh':
                emit(p, c, G.at(0))                        # target p0 is known: emit first
                S = Region(G.at(0), G.base, G.start + pi - G.hoff(), G.end, e_true, no_E=True)
                region(S, dep, children)
                kk = G.k(G.end[0]); pi = kk; b = len(path) - 1; continue
            j += 1
            if t == 'N':
                x = new(dep, x if enc else None); emit(p, c, x); path.append(x); occ.append(j)
            else:
                q = s[1]; s_ = b - q; x = path[s_]; emit(p, c, x)
                loop, locc = path[s_:], occ[s_:]
                del path[s_ + 1:]; del occ[s_ + 1:]
                if len(loop) >= 3: loops.append((locc[0], child_lining(loop)))
                occ[s_] = j; b = s_
            c = x
        assert path == [c0]
        loops.sort(key=lambda t: t[0])
        for _, L in loops:
            children.append((Region(None, L, 0, [len(L) - 1], len(L) - 1), dep + 1))

    while queue:
        G, dep = queue.popleft()
        kids = []
        region(G, dep, kids)
        queue.extend(kids)

    if enc:
        assert len(lab) == len({v for f in faces for v in f}), "vertex not covered"
        assert len(used) == len(faces), "face not covered"
    syms = [e[-1] if e[0] != 'root' else e[1] for e in log]
    return dict(faces=out, log=log, syms=syms, depth=depth, real=real, lab=lab)


def encode3(faces, r, v0): return run(faces, r, v0)
def decode3(syms): return run(symbols=syms)
