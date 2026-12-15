# depthmap.py  version 1  (2026-12-13)  (was biggie.py version 1)
"""TCT-depthmap pipeline: random triangulation -> root -> multilevel equal-area layout -> text-free pictures,
every face coloured by its TC level. Run `python depthmap.py --help` for the options, or use depthmap_ui.py.

Steps
  1. graph: convex hull of random points on the sphere + 60 n random edge flips. With 2 or more
     deep regions the points crowd around irregularly placed lobe centres (smaller lobes optional), with a
     smooth random density variation for organic shapes; the gaps between lobes ('waists') are sparse.
  2. root: degree = number of corners, no diagonal between its neighbours, neighbours of high degree; with
     deep regions, placed where the lobes part early (each lobe keeps a long branch of its own in the TC tree).
     With --root-layer the root may have any degree: a hidden extra vertex goes into one face at the root, the
     layout leaves that vertex out, so the whole root layer is drawn and the outline is that face (3 corners).
  3. layout (multilevel.py): coarsen, re-weighted Tutte equal area + force relaxation on the coarse graph, then
     back up level by level with relaxation; ideal face size from the frame area; inward pull on the few big
     shallow faces; bigger ideal size for the TCs that separate the deep regions.
  4. pictures (render_big.py): 4K and/or 8K, normal (light yellow = level 1) and/or flipped colours, TC tree."""
import sys, os, pickle, random, time, argparse, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from collections import defaultdict

T0 = time.time()
def log(*a): print(f'[{time.time() - T0:6.0f}s]', *a, flush=True)

TAMMES = {2: 180, 3: 120, 4: 109, 5: 90, 6: 90, 7: 78, 8: 74}       # best possible smallest angle between k points

def lobe_centres(k, rng):
    """k irregular directions on the sphere, at least 75% of the best possible spacing apart"""
    m = np.radians(0.75 * TAMMES[k])
    while True:
        C = rng.normal(size=(k, 3)); C /= np.linalg.norm(C, axis=1)[:, None]
        G = C @ C.T; np.fill_diagonal(G, -1)
        if np.arccos(G.max()) >= m: return C, np.arccos(np.clip(G.max(1), -1, 1))

def lobe_graph(n, k, waist, sizes, organic, seed):
    from scipy.spatial import ConvexHull
    from gen import flip_mix
    rng = np.random.default_rng(seed)
    C, near = lobe_centres(k, rng)
    sigma = 0.13 * near                                     # angular radius per lobe (radians)
    if sizes == 'varied':
        sigma = sigma * rng.permutation(np.linspace(0.75, 1.1, k))
    K = 1 / sigma ** 2
    eps = {'sparse': 0.0005, 'medium': 0.006, 'full': 0.02}[waist]
    U = rng.normal(size=(24, 3)); U /= np.linalg.norm(U, axis=1)[:, None]; A = rng.normal(size=24)
    field = lambda P: (A[None, :] * np.exp(5 * (P @ U.T - 1))).sum(1)
    Q = rng.normal(size=(200000, 3)); Q /= np.linalg.norm(Q, axis=1)[:, None]; gq = field(Q); mu, sd = gq.mean(), gq.std()
    dens = lambda P: (eps + np.exp(K[None, :] * (P @ C.T - 1)).sum(1)) * np.exp(organic * (field(P) - mu) / sd)
    mx = dens(Q).max() * 1.5; pts = []
    while sum(len(p) for p in pts) < n:
        P = rng.normal(size=(4 * n, 3)); P /= np.linalg.norm(P, axis=1)[:, None]
        pts.append(P[rng.random(len(P)) < dens(P) / mx])
    P = np.concatenate(pts)[:n]
    lobe = np.argmax(np.exp(K[None, :] * (P @ C.T - 1)), 1)
    log('points per lobe:', np.bincount(lobe, minlength=k).tolist())
    H = ConvexHull(P); faces = []
    for (a, b, c), e in zip(H.simplices, H.equations):
        if np.dot(np.cross(P[b] - P[a], P[c] - P[a]), e[:3]) < 0: b, c = c, b
        faces.append((int(a), int(b), int(c)))
    faces = flip_mix(faces, 60 * n, random.Random(seed))
    return faces, P, C, sigma

def adjacency(faces):
    adj = defaultdict(set)
    for a, b, c in faces: adj[a] |= {b, c}; adj[b] |= {a, c}; adj[c] |= {a, b}
    return adj

def root_ok(adj, v, k, mindeg):
    if k is not None and len(adj[v]) != k: return False
    nb = adj[v]
    if k is not None and k > 3 and not all(len(adj[x] & nb) == 2 for x in nb): return False
    return min(len(adj[x]) for x in nb) >= mindeg

def candidates(adj, k):
    for mindeg in (7, 6, 5, 3):
        ok = [v for v in adj if root_ok(adj, v, k, mindeg)]
        if ok: return ok
    raise SystemExit(f'no vertex of degree {k} found: try another number of corners or seed')

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--n', type=int, default=100000, help='number of vertices (default 100000)')
    ap.add_argument('--regions', type=int, default=1, help='deep regions: 1 = plain uniform random graph, 2 to 8 lobes')
    ap.add_argument('--sizes', choices=['equal', 'varied'], default='varied', help='lobe sizes')
    ap.add_argument('--waist', choices=['sparse', 'medium', 'full'], default='medium', help='how full the gaps between lobes are')
    ap.add_argument('--organic', type=float, default=0.5, help='random density variation, 0 = none (default 0.5)')
    ap.add_argument('--root-layer', action='store_true', help='draw the root layer too (outline: a triangle with the root bottom left)')
    ap.add_argument('--corners', type=int, default=4, help='without root layer: root degree = corners of the outline (3 to 8)')
    ap.add_argument('--separators', type=float, default=3.0, help='ideal size of the TCs between deep regions (1 = no change)')
    ap.add_argument('--shrink-outer', type=float, default=40.0, help='inward pull on the big shallow faces (0 = off)')
    ap.add_argument('--quality', choices=['fast', 'normal', 'fine'], default='normal', help='relaxation steps')
    ap.add_argument('--res', choices=['4k', '8k', 'both'], default='8k')
    ap.add_argument('--colours', choices=['normal', 'flipped', 'both'], default='both')
    ap.add_argument('--no-tree', action='store_true', help='no tree picture')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--out', default='depthmap_out', help='output folder')
    ap.add_argument('--name', default=None, help='file name prefix (default from the settings)')
    a = ap.parse_args()
    from tct_viz import uniform_graph
    from lobe_tree import lobe_report
    a.out = os.path.abspath(a.out); os.makedirs(a.out, exist_ok=True)
    name = a.name or f'depthmap_n{a.n}_r{a.regions}_{"rootlayer" if a.root_layer else f"c{a.corners}"}_s{a.seed}'
    base = os.path.join(a.out, name)
    k = None if a.root_layer else a.corners
    if k is not None and not 3 <= k <= 8: raise SystemExit('corners must be 3 to 8')
    if not 1 <= a.regions <= 8: raise SystemExit('regions must be 1 to 8')

    # 1. graph
    log(f'graph: {a.n} vertices, {a.regions} deep region(s)')
    if a.regions == 1:
        faces = uniform_graph(a.n, seed=a.seed); P = C = None
    else:
        faces, P, C, sigma = lobe_graph(a.n, a.regions, a.waist, a.sizes, a.organic, a.seed)
    adj = adjacency(faces)

    # 2. root
    cand = candidates(adj, k)
    rng = random.Random(a.seed); main_tcs = None
    if a.regions == 1:
        r = rng.choice(sorted(cand))
    else:
        D = np.sort(P[cand] @ C.T, 1)[:, ::-1]
        m = 3 if a.regions >= 3 else 2
        N = {'fast': 3, 'normal': 6, 'fine': 10}[a.quality]
        pool = [cand[i] for i in np.argsort(D[:, 0] - D[:, m - 1])[:N]]
        core = np.degrees(np.median(sigma)) * 0.7
        best = None
        for v in pool:
            d, part, info = lobe_report(faces, P, C, v, core=core)
            own = [d[i] - max(part[tuple(sorted((i, j)))] for j in range(len(C)) if j != i) for i in range(len(C))]
            log(f'  root candidate {v}: lobe depths {d}, own levels per lobe {own}')
            if best is None or (min(own), sum(own)) > best[0]: best = ((min(own), sum(own)), v)
        r = best[1]
    v0 = min(adj[r])
    log(f'root {r} (degree {len(adj[r])}), v0 {v0}')
    tct = (faces, r, v0)
    if a.regions > 1:                                        # deepest TC in each lobe's core
        from tct_viz import analyse
        info = analyse(*tct); dep = info['tc_depth']; main_tcs = []
        for c in C:
            vs = [v for v in adj if v != r and P[v] @ c > np.cos(np.radians(core))]
            if vs: main_tcs.append(max((info['vtc'][v] for v in vs), key=lambda t: dep[t]))
        pickle.dump(main_tcs, open(base + '_main.pkl', 'wb'))
    if a.root_layer:                                         # hidden extra vertex z in the face (r, v0, w)
        f0 = next(g for g in faces if r in g and v0 in g and g[(g.index(r) + 1) % 3] == v0)
        z = max(adj) + 1; x, y, w = f0
        lay = [g for g in faces if g != f0] + [(x, y, z), (y, w, z), (w, x, z)]
        graph = (lay, z, r, tct)                             # layout root z; the real root r is corner 1 (bottom left)
    else:
        graph = (faces, r, v0)
    pickle.dump(graph, open(base + '_graph.pkl', 'wb'))

    # 3. layout
    steps = {'fast': (2000, 800, 1500, 20), 'normal': (8000, 2500, 6000, 40), 'fine': (12000, 4000, 10000, 60)}[a.quality]
    cmd = [sys.executable, os.path.join(HERE, 'multilevel.py'), base + '_graph.pkl', base, '3000', *map(str, steps)]
    if a.shrink_outer > 0: cmd += ['--deflate-level=3', f'--deflate={a.shrink_outer}']
    if a.regions > 1 and a.separators != 1: cmd += [f'--sep-scale={a.separators}', f'--sep-below-scale={1 + (a.separators - 1) / 2}', f'--main={base}_main.pkl']
    log('layout:', ' '.join(os.path.basename(c) for c in cmd[1:]))
    if subprocess.call(cmd, cwd=HERE) != 0: raise SystemExit('layout failed')

    # 4. pictures
    rend = [sys.executable, os.path.join(HERE, 'render_big.py'), base + '_graph.pkl', base + '_final.pkl']
    res = {'4k': [], '8k': ['--8k', '--no-4k'], 'both': ['--8k']}[a.res]
    first = True
    for col in (['normal', 'flipped'] if a.colours == 'both' else [a.colours]):
        extra = (['--flip'] if col == 'flipped' else []) + ([] if first and not a.no_tree else ['--no-tree'])
        subprocess.call(rend + [base + ('_flipped' if col == 'flipped' else '')] + res + extra, cwd=HERE)
        first = False
    import glob
    for f in glob.glob(base + '_L*.pkl') + glob.glob(base + '_tarea.pkl') + glob.glob(base + '_relax_partial.pkl'):
        os.remove(f)                                         # in-between layouts
    log('done:', ', '.join(sorted(f for f in os.listdir(a.out) if f.startswith(name) and f.endswith('.png'))))

if __name__ == '__main__':
    main()
