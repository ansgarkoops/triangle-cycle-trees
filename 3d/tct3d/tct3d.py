"""3D Triangle-Cycle Tree prototype ("shell tree") and cut-border baselines.

ONE routine, `run`, is encoder and decoder.  It works on decoder labels (0, 1, 2, ... in order of
creation) and on decoder-known state only; the only difference is where the next symbol comes from
(an oracle that looks at the real complex, or the model reading the code).

modes
  'tct'   layers of tetrahedra ordered in a tree: root block = star of r; every further block
          completes the stars of the vertices of one lining component (pivot by pivot);
          blocks are processed breadth-first; a new vertex gets level = level(pivot) + 1.
  'flat'  the same star completion, vertices simply in order of creation (no tree, ablation).
  'fifo' / 'lifo'   cut-border style baseline: gates (open triangles) from a queue / stack, no pivots.
  'prio'  cut-border baseline with a global priority: the gate with the largest edge valences first.

symbols, one per tetrahedron (the root tetrahedron is free); gate g = (p, a, b):
  ('N',)     apex is a new vertex
  ('R', i)   apex is the i-th admissible *near* candidate
               pivot modes: vertices on the open triangles at p, breadth-first from g around p
                            (= the boundary of the unfilled hole of the link of p)
               baselines  : apexes of the open triangles sharing an edge with g
  ('E', i)   apex is the i-th admissible vertex on an open triangle at a or b (baselines: at p, a or b)
  ('G', i)   apex is the i-th admissible further vertex in a breadth-first walk over all open triangles from g
  ('A', v)   fallback: absolute decoder label (apex not reachable over edge-adjacent open triangles)
Candidates are re-ordered by the number m of faces of the would-be tetrahedron that are already open
triangles, then by the number of its edges that already exist.  Impossible candidates are excluded (asserted on the encoder side).
"""
from collections import deque, defaultdict
from itertools import combinations


def k3(a, b, c):
    if a > b: a, b = b, a
    if b > c:
        b, c = c, b
        if a > b: a, b = b, a
    return (a, b, c)


class S:            # decoder-known state handed to the model
    pass


def run(model, tets=None, root=None, mode='tct', order='label', gsel='maxval'):
    enc = tets is not None
    pivoting = mode in ('tct', 'flat')
    level = []; vopen = []; deg = []; ntet = []
    eopen = defaultdict(set)          # edge -> third vertices of the open triangles on it
    eset = set()                      # existing edges
    eval_ = defaultdict(int)          # edge -> number of built tetrahedra around it
    tri = {}                          # triangle -> 1 (open) / 2 (closed)
    apexb = {}                        # open triangle -> apex of its built side
    gopen = {}                        # open triangle -> (sequence number, block)
    out = []; real = []; lab = {}; used = set()
    newg = []                         # gates created by the last add()
    st = S(); st.level = level; st.deg = deg; st.ntet = ntet; st.vopen = vopen; st.eopen = eopen
    st.mode = mode
    info = dict(blocks=[], items_per_level=[], fallbackA=0, nG=0, nE=0, nR=0, nN=0, pure_gate_tets=0)
    cur_block = [0]; seq = [0]

    if enc:
        T = defaultdict(list)
        for t in tets:
            t = tuple(sorted(t))
            for i in range(4): T[t[:i] + t[i + 1:]].append(t[i])

    def new(lv, rv=None):
        v = len(level); level.append(lv); vopen.append(set()); deg.append(0); ntet.append(0)
        if enc:
            assert rv not in lab, "vertex introduced twice"
            lab[rv] = v; real.append(rv)
        return v

    def add(p, a, b, x):
        out.append((p, a, b, x)); del newg[:]
        if enc:
            rt = tuple(sorted((real[p], real[a], real[b], real[x])))
            assert rt not in used, "tetrahedron emitted twice"
            used.add(rt)
        for u, v in ((p, a), (p, b), (p, x), (a, b), (a, x), (b, x)):
            e = (u, v) if u < v else (v, u)
            if e not in eset: eset.add(e); deg[u] += 1; deg[v] += 1
            eval_[e] += 1
        for u, v, w, o in ((p, a, b, x), (p, a, x, b), (p, b, x, a), (a, b, x, p)):
            f = k3(u, v, w); ntet[o] += 1
            c = tri.get(f, 0)
            assert c < 2, "triangle would get a third tetrahedron"
            if c == 1:
                tri[f] = 2; del gopen[f]; del apexb[f]
                for y in f: vopen[y].discard(f)
                eopen[(f[0], f[1])].discard(f[2]); eopen[(f[0], f[2])].discard(f[1])
                eopen[(f[1], f[2])].discard(f[0])
            else:
                tri[f] = 1; apexb[f] = o; gopen[f] = (seq[0], cur_block[0]); seq[0] += 1
                for y in f: vopen[y].add(f)
                eopen[(f[0], f[1])].add(f[2]); eopen[(f[0], f[2])].add(f[1]); eopen[(f[1], f[2])].add(f[0])
                newg.append(f)

    def oracle(g):
        """real apex of the unbuilt tetrahedron on the open triangle g"""
        rf = tuple(sorted(real[v] for v in g)); ra = real[apexb[g]]
        y1, y2 = T[rf]
        assert (y1 == ra) != (y2 == ra)
        return y2 if y1 == ra else y1

    def step(p, a, b, k):
        """code one tetrahedron on the open triangle (p, a, b); p = pivot (or None in baseline modes)"""
        g = k3(p, a, b); ap = apexb[g]

        def valid(x):
            if x == ap or x == p or x == a or x == b or not vopen[x]: return False
            if pivoting and not (k <= level[x] <= k + 1): return False
            if tri.get(k3(p, a, x), 0) == 2 or tri.get(k3(p, b, x), 0) == 2 or tri.get(k3(a, b, x), 0) == 2:
                return False
            for u in (p, a, b):
                e = (u, x) if u < x else (x, u)
                if e in eset and not eopen[e]: return False
            return True

        # ---- near candidates
        ring = []; seen = {p, a, b}
        if pivoting:
            q = deque((b, a))
            while q:
                y = q.popleft()
                e = (p, y) if p < y else (y, p)
                for w in sorted(eopen[e]):
                    if w not in seen: seen.add(w); ring.append(w); q.append(w)
            hole = len(ring) + 2
        else:
            for u, v in ((a, b), (p, b), (p, a)):
                e = (u, v) if u < v else (v, u)
                for w in sorted(eopen[e]):
                    if w not in seen: seen.add(w); ring.append(w)
            hole = 0
        def feat(x):
            """decoder-known description of the would-be tetrahedron (p, a, b, x)"""
            F = (tri.get(k3(p, a, x), 0) == 1, tri.get(k3(p, b, x), 0) == 1, tri.get(k3(a, b, x), 0) == 1)
            ne = 0
            for u in (p, a, b):
                if ((u, x) if u < x else (x, u)) in eset: ne += 1
            ncl = 0; vmin = 9
            for (u, v), w, fl in (((p, a), b, F[0]), ((p, b), a, F[1]), ((a, b), p, F[2])):
                if fl:
                    e = (u, v) if u < v else (v, u)
                    if len(eopen[e]) == 2:
                        ncl += 1; vmin = min(vmin, eval_[e])
            return (F[0] + F[1] + F[2], ne, ncl, min(vmin, 7), level[x] - k if pivoting else 0)

        cand = [(feat(x), i, x) for i, x in enumerate(ring) if valid(x)]
        cand.sort(key=lambda c: (-c[0][0], -c[0][1], c[1]))
        R = [c[2] for c in cand]; fR = [c[0] for c in cand]
        # ---- second tier: vertices on open triangles at a or b (at p, a or b without a pivot)
        near = []
        for u in ((a, b) if pivoting else (p, a, b)):
            for f in sorted(vopen[u], key=lambda f: gopen[f][0]):
                for w in f:
                    if w not in seen: seen.add(w); near.append(w)
        cand = [(feat(x), i, x) for i, x in enumerate(near) if valid(x)]
        cand.sort(key=lambda c: (-c[0][0], -c[0][1], c[1]))
        E = [c[2] for c in cand]; fE = [c[0] for c in cand]

        def far():
            sg = {g}; q = deque([g]); first = True; seen2 = set(seen)
            while q:
                h = q.popleft()
                es = ((a, b), (p, b), (p, a)) if first else ((h[0], h[1]), (h[0], h[2]), (h[1], h[2]))
                first = False
                for u, v in es:
                    e = (u, v) if u < v else (v, u)
                    for w in sorted(eopen[e]):
                        hk = k3(u, v, w)
                        if hk in sg: continue
                        sg.add(hk); q.append(hk)
                        if w not in seen2:
                            seen2.add(w)
                            if valid(w): yield w

        st.p = p; st.a = a; st.b = b; st.k = k; st.R = R; st.nR = len(R); st.hole = hole
        st.fR = fR; st.E = E; st.fE = fE; st.nE = len(E); st.nv = len(level)
        st.val = sorted((min(eval_[(p, a) if p < a else (a, p)], 6), min(eval_[(p, b) if p < b else (b, p)], 6)))
        st.vab = min(eval_[(a, b) if a < b else (b, a)], 6)
        eab = (a, b) if a < b else (b, a); st.nab = len(eopen[eab]) - 1
        sym = None
        if enc:
            xr = oracle(g)
            if xr not in lab: sym = ('N',)
            else:
                xl = lab[xr]
                assert valid(xl), "true apex was excluded"
                if xl in R: sym = ('R', R.index(xl))
                elif xl in E: sym = ('E', E.index(xl))
                else:
                    for i, w in enumerate(far()):
                        if w == xl: sym = ('G', i); break
                    else: sym = ('A', xl)
        sym = model.step(st, sym)
        t = sym[0]
        if t == 'N':
            x = new(k + 1 if pivoting else 0, xr if enc else None); info['nN'] += 1
        elif t == 'R':
            x = R[sym[1]]; info['nR'] += 1
        elif t == 'E':
            x = E[sym[1]]; info['nE'] += 1
        elif t == 'G':
            for i, w in enumerate(far()):
                if i == sym[1]: x = w; break
            info['nG'] += 1
        else:
            x = sym[1]; info['fallbackA'] += 1; assert valid(x)
        st.prev = t
        add(p, a, b, x)

    def pivot(p):
        k = level[p]; st.prev = 'S'
        if gsel == 'stack':
            stack = sorted(vopen[p], key=lambda f: gopen[f][0])
            while vopen[p]:
                g = stack.pop()
                if g not in vopen[p]: continue
                a, b = [v for v in g if v != p]
                step(p, a, b, k)
                for f in newg:
                    if p in f: stack.append(f)
            return
        sgn = 1 if gsel == 'maxval' else -1
        while vopen[p]:
            best = None
            for g in vopen[p]:
                a, b = [v for v in g if v != p]
                va = eval_[(p, a) if p < a else (a, p)]; vb = eval_[(p, b) if p < b else (b, p)]
                key = (sgn * max(va, vb), sgn * min(va, vb), gopen[g][0])
                if best is None or key > best[0]: best = (key, a, b)
            step(p, best[1], best[2], k)

    # ---------------- root tetrahedron (free)
    if enc:
        r, v0, v1, v2 = root
        assert tuple(sorted(root)) in {tuple(sorted(t)) for t in tets}
    R0 = new(0, r if enc else None)
    A0, B0, C0 = (new(1 if pivoting else 0, v if enc else None) for v in ((v0, v1, v2) if enc else (0, 0, 0)))
    st.prev = 'S'; cur_block[0] = 1      # the free root tetrahedron belongs to the root block
    add(R0, A0, B0, C0)

    if mode == 'tct':
        queue = deque([([R0], 0, None)])       # item = (pivots, level of the pivots, parent block)
        nblock = 0
        while queue:
            lv = queue[0][1]; cnt = 0
            while queue and queue[0][1] == lv:
                piv, _, parent = queue.popleft()
                piv = [p for p in piv if vopen[p]]
                if not piv: continue
                nblock += 1; cur_block[0] = nblock; n0 = len(out); cnt += 1
                for p in piv:
                    if vopen[p]: pivot(p)
                info['blocks'].append(dict(id=nblock, level=lv, parent=parent, tets=len(out) - n0, first=n0))
            # end of the level: every vertex of level <= lv is complete, every open triangle is pure level lv+1
            assert all(level[v] == lv + 1 for f in gopen for v in f)
            comp = []; seenf = set()
            for f in sorted(gopen, key=lambda f: gopen[f][0]):
                if f in seenf: continue
                seenf.add(f); q = deque([f]); vs = []; sv = set(); gs = []
                while q:
                    h = q.popleft(); gs.append(h)
                    for v in h:
                        if v not in sv: sv.add(v); vs.append(v)
                    for u, v in ((h[0], h[1]), (h[0], h[2]), (h[1], h[2])):
                        for w in sorted(eopen[(u, v)]):
                            hk = k3(u, v, w)
                            if hk not in seenf: seenf.add(hk); q.append(hk)
                if order == 'label': vs.sort()
                comp.append((vs, lv + 1, gopen[f][1], gs))
            info['items_per_level'].append([(c[1], c[2], list(c[3])) for c in comp])
            queue.extend((c[0], c[1], c[2]) for c in comp)
    elif mode == 'flat':
        i = 0
        while i < len(level):
            if vopen[i]: pivot(i)
            i += 1
    elif mode == 'prio':                  # baseline: globally most "closable" gate first (max edge valence)
        import heapq
        def gkey(g):
            v = sorted((eval_[(g[0], g[1])], eval_[(g[0], g[2])], eval_[(g[1], g[2])]))
            return (-v[2], -v[1], gopen[g][0])
        heap = [(gkey(g), g) for g in gopen]; heapq.heapify(heap)
        while heap:
            key, g = heapq.heappop(heap)
            if g not in gopen: continue
            k2 = gkey(g)
            if k2 != key: heapq.heappush(heap, (k2, g)); continue
            step(g[0], g[1], g[2], 0)
            for f in newg: heapq.heappush(heap, (gkey(f), f))
    else:
        dq = deque(sorted(gopen))
        while dq:
            g = dq.popleft() if mode == 'fifo' else dq.pop()
            if g not in gopen: continue
            step(g[0], g[1], g[2], 0)
            dq.extend(newg)
    assert not gopen, "open triangles left"
    if enc:
        assert len(lab) == len({v for t in tets for v in t}), "vertex not covered"
        assert len(used) == len(tets), "tetrahedron not covered"
    info.update(tets=out, level=level, real=real, lab=lab)
    return info
