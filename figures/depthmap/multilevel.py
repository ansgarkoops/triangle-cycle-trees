# multilevel.py  version 11  (2026-12-13)
"""Equal-area layout for very big triangulations in a 16:9 frame. The layout root is left out; its k neighbours
are pinned to the corners of a k-gon stretched to fill the frame (k = 4: the frame's own corners), v0 at the
bottom left. The graph file may carry a 4th item (faces, r, v0) naming the TCT root, when that differs from
the layout root (e.g. a hidden extra vertex, so that the whole root layer is drawn).

Why: at 100,000 vertices the re-weighted Tutte start collapses (face areas spread over 10^20 and more, too
much for the linear solves), so the plain method (re-weighted Tutte, then relaxation) cannot start there. Instead:
  1. coarsen: contract edges (only edges whose ends have exactly two common neighbours, so the graph stays a
     simple triangulation; never the root, the outline or the outline's neighbours, so the corners keep
     their fans of faces) in rounds, until at most `coarse` vertices are left;
  2. lay the coarsest graph out with the plain method: re-weighted Tutte equal area (gamma 0.25), then the
     short-range force relaxation of relax_big (pulling bands, push from the 12 nearest vertices and from the
     opposite edge of every face);
  3. undo the contractions round by round: each removed vertex is put back inside its own faces next to its
     partner (a position where all its faces keep their orientation), a few relaxation steps after each round,
     and a longer relaxation each time the vertex count has doubled (a 'level'), with the same forces.
The final look comes from the same relaxation as the plain method. One change for the fixed frame: the ideal face size
(the distance where push and pull balance) is the frame area divided by the number of faces, not the median
face, so the drawing fills the frame instead of floating inside it.
Options (applied at every level):
  --deflate-level=L --deflate=w  faces whose three vertices all come from TC levels <= L get an inward pull
                                 (w * area), so the few big shallow faces shrink and the deep part fills the frame
  --tc-scale=s                   vertices of the TC where the tree splits into its two deep branches get ideal
                                 size s (area s^2): that band gets more room
  --sep-from=L                   only separators from level L on
  --main=file.pkl                list of deep TCs to separate (instead of the 3 deepest at the split level)
  --sep-scale=s [--sep-below=k --sep-below-scale=s2]
                                 deep branches = the 3 (--branches=n) deepest TCs at the level where they are apart; separator TCs (deeper
                                 than the inward-pull levels, still leading to 2 or more deep branches) get size
                                 s, and the first k levels of each branch below them size s2: thicker bands
                                 between the deep regions
Usage: python multilevel.py graph.pkl name [coarse=3000] [steps_coarse=8000] [steps_level=2500] [steps_last=5000] [steps_round=40]"""
import sys, pickle, random, time; sys.path.insert(0, '.')
import numpy as np
from collections import defaultdict
from tutte_area import tutte_area
from relax_big import relax

T0 = time.time()
def log(*a): print(f'[{time.time() - T0:6.0f}s]', *a, flush=True)

def canon(f):
    i = f.index(min(f)); return f[i:] + f[:i]

class Tri:
    def __init__(self, faces):
        self.faces = set(); self.vf = defaultdict(set); self.adj = defaultdict(set)
        for f in faces: self.add(canon(tuple(f)))
        for a, b, c in self.faces: self.adj[a] |= {b, c}; self.adj[b] |= {a, c}; self.adj[c] |= {a, b}
    def add(self, f):
        self.faces.add(f)
        for v in f: self.vf[v].add(f)
    def rem(self, f):
        self.faces.discard(f)
        for v in f: self.vf[v].discard(f)
    def contract(self, u, v):                    # v disappears into u
        Fv = list(self.vf[v]); a, b = self.adj[u] & self.adj[v]
        for f in Fv: self.rem(f)
        for f in Fv:
            if u not in f: self.add(canon(tuple(u if x == v else x for x in f)))
        for x in self.adj[v]:
            self.adj[x].discard(v)
            if x != u: self.adj[x].add(u); self.adj[u].add(x)
        self.adj[u].discard(v); del self.adj[v]; del self.vf[v]
        return (u, v, Fv, (a, b))
    def split(self, rec):
        u, v, Fv, (a, b) = rec
        for f in Fv:
            if u not in f: self.rem(canon(tuple(u if x == v else x for x in f)))
        for f in Fv: self.add(f)
        nb = {x for f in Fv for x in f} - {v}
        for x in nb - {u, a, b}: self.adj[x].discard(u); self.adj[u].discard(x)
        for x in nb: self.adj[x].add(v)
        self.adj[v] = set(nb)

def coarsen_round(G, protect, rng):
    marked = set(); recs = []
    order = list(G.adj); rng.shuffle(order)
    for v in order:
        if v in marked or v in protect or v not in G.adj: continue
        best = None
        for u in G.adj[v]:
            if u in marked or u in protect: continue
            com = G.adj[u] & G.adj[v]
            if len(com) != 2 or any(len(G.adj[x]) < 4 for x in com): continue
            if best is None or len(G.adj[u]) < len(G.adj[best]): best = u
        if best is not None:
            marked |= {best, v} | G.adj[best] | G.adj[v]   # far apart: every return lands among old vertices
            recs.append(G.contract(best, v))
    return recs

FRAME = {'area': 4 * 16 / 9}

def frame_corners(k, W=16 / 9, H=1.0):
    """k corners, clockwise from the bottom left, of a regular k-gon stretched to touch all four frame sides"""
    a = np.radians(225 - 360 * np.arange(k) / k)
    P = np.c_[np.cos(a), np.sin(a)]
    lo, hi = P.min(0), P.max(0)
    return np.c_[-W + 2 * W * (P[:, 0] - lo[0]) / (hi[0] - lo[0]), -H + 2 * H * (P[:, 1] - lo[1]) / (hi[1] - lo[1])]

def area(P, f):
    (x0, y0), (x1, y1), (x2, y2) = P[f[0]], P[f[1]], P[f[2]]
    return (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)

from itertools import combinations
_TRI = {}

def maxmin_spot(P, w, faces):
    """position of w that maximises the smallest area of its faces (areas are linear in the position of w,
    so the best spot is where three of them are equal: try all triples, keep the best)"""
    A = []; C = []
    for f in faces:
        i = f.index(w); x, y = P[f[(i + 1) % 3]], P[f[(i + 2) % 3]]
        A.append((x[1] - y[1], -(x[0] - y[0]))); C.append(x[0] * y[1] - x[1] * y[0])
    A = np.array(A); C = np.array(C); k = len(C)
    if k not in _TRI: _TRI[k] = np.array(list(combinations(range(k), 3)))
    T = _TRI[k]; i, j, l = T[:, 0], T[:, 1], T[:, 2]
    M = np.stack([A[i] - A[j], A[i] - A[l]], axis=1); rhs = np.stack([C[j] - C[i], C[l] - C[i]], axis=1)
    det = M[:, 0, 0] * M[:, 1, 1] - M[:, 0, 1] * M[:, 1, 0]
    ok = np.abs(det) > 1e-300
    if not ok.any(): return None, -1
    M, rhs, det = M[ok], rhs[ok], det[ok]
    px = (rhs[:, 0] * M[:, 1, 1] - M[:, 0, 1] * rhs[:, 1]) / det
    py = (M[:, 0, 0] * rhs[:, 1] - rhs[:, 0] * M[:, 1, 0]) / det
    val = (A[:, 0][None, :] * px[:, None] + A[:, 1][None, :] * py[:, None] + C[None, :]).min(axis=1)
    b = int(np.argmax(val)); return (px[b], py[b]), val[b]

def place(P, rec, adj, vf):
    how = _place(P, rec, adj)
    u, v = rec[0], rec[1]
    for w in (v, u, v):
        cur = min(area(P, f) for f in vf[w])
        p, val = maxmin_spot(P, w, list(vf[w]))
        if p is not None and val > cur:
            old = P[w]; P[w] = p
            if min(area(P, f) for f in vf[w]) <= cur: P[w] = old
    return how

def _place(P, rec, adj):
    """position for the returning vertex v: all its faces must keep positive orientation"""
    u, v, Fv, (a, b) = rec
    nb = [x for x in adj[v]]
    cen = np.mean([P[x] for x in nb], axis=0); pu = np.array(P[u])
    def ok(p):
        P[v] = (p[0], p[1]); return all(area(P, f) > 0 for f in Fv)
    if ok(cen): return 0
    for t in 0.5 ** np.arange(1, 40):
        if ok(pu + t * (cen - pu)): return 1
    # bisector of the corner at u between a and b, on v's side
    others = [x for x in nb if x not in (u, a, b)]
    da = np.array(P[a]) - pu; db = np.array(P[b]) - pu
    d = da / np.linalg.norm(da) + db / np.linalg.norm(db)
    if others and np.dot(d, np.array(P[others[0]]) - pu) < 0: d = -d
    if np.linalg.norm(d) < 1e-300: d = np.array([-da[1], da[0]])
    L = min(np.linalg.norm(np.array(P[x]) - pu) for x in nb if x != u)
    for dd in (d, -d):
        for t in 0.5 ** np.arange(1, 60):
            if ok(pu + t * L * dd / np.linalg.norm(dd)): return 2
    raise RuntimeError(f'no valid place for vertex {v}')

OPT = {}

def run_relax(G, r, bnd_ids, v0, P, steps, tag):
    Vs = sorted(set(G.adj) - {r}); idx = {v: i for i, v in enumerate(Vs)}
    F = np.array([[idx[x] for x in f] for f in G.faces if r not in f])
    X = np.array([P[v][0] for v in Vs]); Y = np.array([P[v][1] for v in Vs])
    bnd = np.array([idx[v] for v in bnd_ids]); mov = np.ones(len(Vs), bool); mov[bnd] = False
    A = 0.5 * ((X[F[:, 1]] - X[F[:, 0]]) * (Y[F[:, 2]] - Y[F[:, 0]]) - (X[F[:, 2]] - X[F[:, 0]]) * (Y[F[:, 1]] - Y[F[:, 0]]))
    if A.min() <= 1e-9 * np.median(A):
        bad = np.argsort(A)[:5]
        log(f'  {tag}: thin faces before relax: {[(tuple(Vs[i] for i in F[j]), A[j]) for j in bad]}')
        pickle.dump((dict(P), [tuple(Vs[i] for i in F[j]) for j in bad]), open('debug_thin.pkl', 'wb'))
    rep = lambda it, X, Y: log(f'  {tag}: relax step {it}') if it % 1000 == 0 else None
    import math
    l0 = math.sqrt(4 * (FRAME['area'] / len(F)) / math.sqrt(3))      # equilateral face of area frame / faces
    vsc = dfl = None
    if OPT.get('vlev') is not None:
        vl = np.array([OPT['vlev'][v] for v in Vs]); vt = np.array([OPT['vtc'][v] for v in Vs])
        vsc = np.array([OPT['tsc'].get(t, 1.0) for t in vt])
        dfl = np.where(vl[F].max(1) <= OPT['dlev'], OPT['dw'], 0.0)
    X, Y = relax(X, Y, F, bnd, idx[v0], iters=steps, movable=mov, report=rep, l0=l0, vscale=vsc, deflate=dfl)
    for i, v in enumerate(Vs): P[v] = (X[i], Y[i])
    return Vs, F, bnd, idx[v0], X, Y

if __name__ == '__main__':
    g = pickle.load(open(sys.argv[1], 'rb')); name = sys.argv[2]
    faces, r, v0 = g[:3]
    tct = g[3] if len(g) > 3 else (faces, r, v0)                    # TCT root (for colours, levels, options)
    arg = lambda i, d: int(sys.argv[i]) if len(sys.argv) > i and not sys.argv[i].startswith('--') else d
    coarse, s_coarse, s_level, s_last, s_round = arg(3, 3000), arg(4, 8000), arg(5, 2500), arg(6, 5000), arg(7, 40)
    G = Tri(faces)
    opt = lambda k, d: float(next((a.split('=')[1] for a in sys.argv if a.startswith(k + '=')), d))
    if any(a.startswith('--deflate') or a.startswith('--tc-scale') for a in sys.argv):
        from tct_viz import analyse
        from pick_root import score
        info = analyse(*tct); dep = info['tc_depth']
        OPT.update(vlev={v: dep[info['vtc'][v]] for v in info['vtc']}, vtc=dict(info['vtc']),
                   split=score(info)[0][1], tc_scale=opt('--tc-scale', 1.0),
                   dlev=int(opt('--deflate-level', 0)), dw=opt('--deflate', 0.0))
        tsc = {OPT['split']: OPT['tc_scale']}
        if any(a.startswith('--sep-scale') for a in sys.argv):
            par = info['tc_parent']; D = max(dep.values()); Hd = round(0.7 * D)
            h = dict(dep); kids = defaultdict(list)
            for t in sorted(dep, key=lambda t: -dep[t]):
                p = par.get(t)
                if p is not None and p in h: h[p] = max(h[p], h[t])
            for t, p in par.items():
                if p is not None: kids[p].append(t)
            mainf = next((a[7:] for a in sys.argv if a.startswith('--main=')), None)
            if mainf:                                    # given deep TCs (e.g. the deepest TC of each lobe)
                main = set(pickle.load(open(mainf, 'rb')))
            else:
                from pick_junction import deep_split
                L3 = deep_split(info)[0]                 # level where the deep branches are apart
                nb = int(opt('--branches', 3))
                main = set(sorted((t for t in dep if dep[t] == L3), key=lambda t: -h[t])[:nb])
            nd = {}
            for t in sorted(dep, key=lambda t: -dep[t]):
                nd[t] = 1 if t in main else sum(nd.get(c, 0) for c in kids[t])
            seps = [t for t in dep if nd[t] >= 2 and dep[t] > max(OPT['dlev'], int(opt('--sep-from', 0)) - 1)]
            tsc = {}
            kb, s2 = int(opt('--sep-below', 3)), opt('--sep-below-scale', 1.8)
            for t in seps:
                tsc[t] = opt('--sep-scale', 2.5)
                front = [c for c in kids[t] if nd[c] < 2]
                for _ in range(kb):
                    for c in front: tsc.setdefault(c, s2)
                    front = [g for c in front for g in kids[c]]
            log(f'separators: {len(seps)} TCs at levels {sorted({dep[t] for t in seps})}, {len(tsc)} TCs enlarged')
        OPT['tsc'] = tsc
        log(f"options: split TC {OPT['split']} size x{OPT['tc_scale']}, inward pull {OPT['dw']} on levels <= {OPT['dlev']}")
    nxt = {}
    for g in faces:
        if r in g: i = g.index(r); nxt[g[(i + 1) % 3]] = g[(i + 2) % 3]
    ring = [v0]
    while nxt[ring[-1]] != v0: ring.append(nxt[ring[-1]])
    assert len(ring) >= 3
    protect = {r, *ring} | {x for v in ring for x in G.adj[v]}     # corners keep all their faces
    rng = random.Random(0); levels = []      # levels: lists of rounds
    while len(G.adj) - 1 > coarse:
        start = len(G.adj) - 1; rounds = []
        while len(G.adj) - 1 > max(coarse, start // 2):
            recs = coarsen_round(G, protect, rng)
            if not recs: break
            rounds.append(recs)
        levels.append(rounds)
        log(f'coarsen: level with {len(rounds)} rounds, {len(G.adj) - 1} vertices left')
        if not rounds: break
    # --- coarsest graph: the plain method
    Vs = sorted(set(G.adj) - {r}); idx = {v: i for i, v in enumerate(Vs)}
    F = np.array([[idx[x] for x in f] for f in G.faces if r not in f]); bnd = np.array([idx[v] for v in ring])
    outline = frame_corners(len(ring))
    FRAME['area'] = 0.5 * abs(np.dot(outline[:, 0], np.roll(outline[:, 1], -1)) - np.dot(outline[:, 1], np.roll(outline[:, 0], -1)))
    sc = []
    X, Y = tutte_area(F, bnd, gamma=0.25, outline=outline,
                      report=lambda it, X, Y, A, g: sc.append(np.mean(np.abs(np.log(A / A.mean())))))
    log(f'coarsest ({len(Vs)} vertices): Tutte area, mean |log(area/mean)| {sc[0]:.2f} -> {min(sc):.2f}')
    P = {v: (X[i], Y[i]) for i, v in enumerate(Vs)}
    out = run_relax(G, r, ring, v0, P, s_coarse, 'coarsest')
    pickle.dump(out, open(f'{name}_L{len(levels)}.pkl', 'wb'))
    if '--coarse-only' in sys.argv: sys.exit()
    # --- back up, level by level
    for k in range(len(levels) - 1, -1, -1):
        how = [0, 0, 0]
        for j, rnd in enumerate(reversed(levels[k])):
            for rec in reversed(rnd):
                G.split(rec); how[place(P, rec, G.adj, G.vf)] += 1
            if j < len(levels[k]) - 1: run_relax(G, r, ring, v0, P, s_round, f'level {k} round')
        log(f'level {k}: {len(G.adj) - 1} vertices back (placed at centroid {how[0]}, towards it {how[1]}, '
            f'beside partner {how[2]})')
        out = run_relax(G, r, ring, v0, P, s_last if k == 0 else s_level, f'level {k}')
        pickle.dump(out, open(f'{name}_L{k}.pkl', 'wb'))
    pickle.dump(out, open(f'{name}_final.pkl', 'wb'))
    X, Y, F = out[4], out[5], out[1]
    A = 0.5 * ((X[F[:, 1]] - X[F[:, 0]]) * (Y[F[:, 2]] - Y[F[:, 0]]) - (X[F[:, 2]] - X[F[:, 0]]) * (Y[F[:, 1]] - Y[F[:, 0]]))
    log(f'done: {len(X)} vertices, {len(F)} faces, flipped {(A <= 0).sum()}, area max/min {A.max() / A.min():.3g}')
