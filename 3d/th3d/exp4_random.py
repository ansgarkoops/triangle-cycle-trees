"""E4: what really occurs in distance layers of a triangulated 3-sphere (Delaunay of random points in a
ball + a vertex at infinity; root = random vertex).  Level k: P = V_{k-1}, C = V_k, deep = V_{>=k+1}.
A-simplex: subset of C with a P-vertex in its link;  Y-simplex: subset of C with no P-vertex in its link.
Pockets beyond level k = connected components W of G[V_{>=k+1}]."""
import sys, itertools
import numpy as np
from collections import Counter, defaultdict, deque
from scipy.spatial import Delaunay
fs = frozenset

def sphere_complex(X):
    D = Delaunay(X); N = len(X); tets = [fs(map(int, t)) for t in D.simplices]
    fc = Counter(f for t in tets for f in map(fs, itertools.combinations(sorted(t), 3)))
    tets += [f | {N} for f, c in fc.items() if c == 1]
    return tets, N + 1

def analyse(tets, nv, root, verbose=False):
    adj = defaultdict(set); f2t = defaultdict(list); e2l = defaultdict(set)
    for i, t in enumerate(tets):
        for a, b in itertools.combinations(sorted(t), 2):
            adj[a].add(b); adj[b].add(a); e2l[fs((a, b))] |= t - {a, b}
        for f in itertools.combinations(sorted(t), 3): f2t[fs(f)].append(i)
    dist = {root: 0}; q = deque([root])
    while q:
        x = q.popleft()
        for y in adj[x]:
            if y not in dist: dist[y] = dist[x] + 1; q.append(y)
    rows = []
    for k in range(1, max(dist.values()) + 1):
        st = Counter()
        lev = lambda s: [dist[v] for v in s]
        # components of deep vertices
        comp = {}
        for v in range(nv):
            if dist[v] > k and v not in comp:
                comp[v] = v; q = [v]
                while q:
                    x = q.pop()
                    for y in adj[x]:
                        if dist[y] > k and y not in comp: comp[y] = v; q.append(y)
        isY = {}
        for e, L in e2l.items():
            if all(dist[v] == k for v in e):
                if any(dist[v] == k - 1 for v in L): st['A-edges'] += 1; isY[e] = False
                else:
                    isY[e] = True; st['Y-edges'] += 1
                    if all(dist[v] > k for v in L): st['Y-edges threaded (link all deep)'] += 1
        for f, ts in f2t.items():
            if all(dist[v] == k for v in f):
                o = [next(iter(tets[i] - f)) for i in ts]; lo = sorted(dist[v] - k for v in o)
                if lo[0] == -1:
                    st['A-faces'] += 1
                    if lo[1] == -1: st['Z-faces (layer on both sides)'] += 1
                else:
                    ny = sum(isY[fs(e)] for e in itertools.combinations(sorted(f), 2))
                    st[f'Y-faces with {ny} Y-edges'] += 1
                    if lo == [0, 0]: st['Y-faces tet|tet'] += 1
                    elif lo[0] == 0: st['Y-faces tet|pocket'] += 1
                    elif comp[o[0]] == comp[o[1]]: st['Y-faces membrane (same pocket both sides)'] += 1
                    else: st['Y-faces pocket|pocket'] += 1
        st['Y-tets'] = sum(all(dist[v] == k for v in t) for t in tets)
        # pockets: topology of K[W] and of the resolved lining
        chi = Counter(); size = Counter(comp.values())
        for t in tets:
            for r in range(1, 5):
                for s in itertools.combinations(sorted(t), r):
                    if all(dist[v] > k for v in s): chi[(comp[s[0]], s)] = (-1) ** (r - 1)
        cchi = Counter()
        for (c, s), x in chi.items(): cchi[c] += x
        # lining: sided faces (face, tet on the pocket side)
        sided = defaultdict(list)
        for i, t in enumerate(tets):
            d = [v for v in t if dist[v] > k]
            if len(d) == 1: sided[comp[d[0]]].append((t - {d[0]}, i))
        for c in size:
            S = sided[c]; idx = {s: j for j, s in enumerate(S)}
            par = list(range(len(S))); cpar = {}
            def find(P, x):
                while P[x] != x: P[x] = P[P[x]]; x = P[x]
                return x
            def cfind(x):
                cpar.setdefault(x, x)
                while cpar[x] != x: cpar[x] = cpar[cpar[x]]; x = cpar[x]
                return x
            for (f, i) in S:
                for e in itertools.combinations(sorted(f), 2):
                    e = fs(e); cur = i; ent = f                      # rotate around e through the pocket
                    while True:
                        y = next(iter(tets[cur] - ent)); ex = e | {y}
                        if dist[y] <= k: break
                        cur = next(j for j in f2t[ex] if j != cur); ent = ex
                    a, b = idx[(f, i)], idx[(ex, cur)]
                    par[find(par, a)] = find(par, b)
                    for v in e: cpar[cfind((a, v))] = cfind((b, v))
            comps = defaultdict(list)
            for j in range(len(S)): comps[find(par, j)].append(j)
            occ = defaultdict(set)
            for j in range(len(S)):
                for v in S[j][0]: occ[find(par, j)].add(cfind((j, v)))
            gen = []; pin = False
            for r, js in comps.items():
                F = len(js); V = len(occ[r]); x = V - F * 3 // 2 + F; gen.append((2 - x) // 2)
                pin |= V > len(set().union(*[S[j][0] for j in js]))
            b1 = 1 - cchi[c]
            st['pockets'] += 1
            st['pockets b1(K[W])>0'] += b1 > 0
            st['pockets lining = one sphere'] += gen == [0]
            st['pockets lining = one sphere, unpinched'] += gen == [0] and not pin
            st['pockets lining has genus>0 component'] += any(g > 0 for g in gen)
            st['pockets lining disconnected'] += len(gen) > 1
            st['pockets sphere lining but b1>0 (threaded)'] += gen == [0] and b1 > 0
            st['max lining genus'] = max(st['max lining genus'], max(gen))
            if verbose: print(f"   level {k} pocket size {size[c]} b1={b1} lining genera {gen} pinched={pin}")
        rows.append((k, sum(1 for v in dist if dist[v] == k), st))
    return rows

def pillar(tube):
    rng = np.random.default_rng(1); h = 0.3
    pts = [(0, 0, h), (0, 0, -h)] + [(np.cos(t), np.sin(t), 0) for t in np.arange(8) * np.pi / 4]
    if not tube: pts += [(0.5 * np.cos(t), 0.5 * np.sin(t), 0) for t in np.arange(5) * 2 * np.pi / 5 + 0.1]
    else:
        for i in range(12):
            t = i * np.pi / 6
            pts.append((0.62 * np.cos(t), 0.62 * np.sin(t), 0))                       # core circle (deep)
            for j in range(6):
                s = j * np.pi / 3 + 0.2
                r = 0.62 + 0.2 * np.cos(s); pts.append((r * np.cos(t + .1), r * np.sin(t + .1), 0.2 * np.sin(s)))
    X = np.array(pts) + rng.normal(scale=1e-4, size=(len(pts), 3))
    return X

if __name__ == '__main__':
    if sys.argv[1] == 'pillar':
        for tube in (0, 1):
            X = pillar(tube); tets, nv = sphere_complex(X)
            print(f"pillar example tube={tube}: {nv} vertices, {len(tets)} tets, edge (0,1) present:",
                  any({0, 1} <= t for t in tets), "link of (0,1):",
                  sorted(set().union(*[t - {0, 1} for t in tets if {0, 1} <= t])))
            for k, nk, st in analyse(tets, nv, nv - 1, verbose=True):
                print(f"  level {k} |C|={nk}", {a: b for a, b in sorted(st.items()) if b})
    else:
        N = int(sys.argv[1]); seeds = int(sys.argv[2])
        tot = defaultdict(Counter)
        for s in range(seeds):
            rng = np.random.default_rng(s)
            X = rng.normal(size=(N, 3)); X /= np.linalg.norm(X, axis=1)[:, None]; X *= rng.uniform(size=(N, 1)) ** (1 / 3)
            tets, nv = sphere_complex(X)
            for k, nk, st in analyse(tets, nv, int(rng.integers(N))):
                tot[k]['|C|'] += nk
                for a, b in st.items():
                    if a.startswith('max'): tot[k][a] = max(tot[k][a], b)
                    else: tot[k][a] += b
        print(f"N={N} seeds={seeds}")
        keys = sorted({a for k in tot for a in tot[k]})
        ks = sorted(tot)
        print(f"{'level':46s}" + ''.join(f"{k:>8d}" for k in ks))
        for a in keys: print(f"{a:46s}" + ''.join(f"{tot[k][a]:>8d}" for k in ks))
