# route_morse.py  version 1.0  (2026-12-28): tests two ideas from the peaks-and-passes view on TCT routing
"""Usage: python3 route_morse.py n graphs pairs seed

For random triangulations from sample_<n>_faces.json (rooted at the vertex stored in sample_<n>.json):
  TC tree   : the TCs that introduce level j are the components of G[d >= j] (split tree of d).
  T_j(C)    : faces with levels {j-1, j} whose level-j vertices lie in C; delta_T = distance in those faces.
  Routes for a pair (u, v), each the length of an actual walk (so an upper bound on d(u, v)):
    fixed   : climb from u and v along a fixed parent (one rung per vertex, smallest-id neighbour one level down),
              land at x, y on level j, cross T_j with delta_T(x, y); best over all common ancestors j and via r.
    pass    : fixed, plus: if u, v lie in sibling pockets of T_k (k = deepest common level) whose linings share a
              vertex z (a Z-pinch or a Y-chord end), and z can be reached from both by strictly descending paths,
              the route over z of length (d(u) - k) + (d(v) - k)  [= the lower bound, so exact].
    best    : climb to the best landing points (any strictly descending path), then cross: the most any choice of
              climb can achieve within the Section 11 route shape.
  Test 2 (peaks): for every pair, the lowest ceiling h such that a shortest u-v path stays in G[d <= h].
              'over high ground' = h > max(d(u), d(v)): every shortest path climbs above both ends.
"""
import sys, json, random
from collections import deque, defaultdict

def bfs(adj, srcs, allowed=None):
    dist = {}
    dq = deque()
    for s, c in srcs:
        if s not in dist or c < dist[s]:
            dist[s] = c
    # sources may carry different starting costs: use 0-1-free Dijkstra by bucket
    buckets = defaultdict(list)
    for s, c in dist.items(): buckets[c].append(s)
    out = {}
    if not buckets: return out
    b = min(buckets)
    maxb = max(buckets)
    while buckets:
        if b not in buckets:
            b += 1; continue
        layer = buckets.pop(b)
        for x in layer:
            if x in out: continue
            out[x] = b
            for y in adj[x]:
                if y not in out and (allowed is None or y in allowed):
                    buckets[b + 1].append(y)
        b += 1
    return out

def main():
    n, G, P, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    allfaces = json.load(open('sample_%s_faces.json' % n))
    roots = [row['root'][0] for row in json.load(open('sample_%s.json' % n))['rows']]
    rng = random.Random(seed)
    rec = []
    for gi in range(G):
        faces = allfaces[gi]; r = roots[gi]
        adj = defaultdict(set)
        for a, b, c in faces:
            adj[a] |= {b, c}; adj[b] |= {a, c}; adj[c] |= {a, b}
        V = sorted(adj)
        d = bfs(adj, [(r, 0)])
        L = max(d.values())
        # components of G[d >= j], j = 1..L
        comp = {}            # (j, v) -> component id at level j
        for j in range(1, L + 1):
            seen = set()
            for v in V:
                if d[v] >= j and v not in seen:
                    cid = (j, v)
                    st = [v]; seen.add(v)
                    while st:
                        x = st.pop(); comp[(j, x)] = cid
                        for y in adj[x]:
                            if d[y] >= j and y not in seen:
                                seen.add(y); st.append(y)
        # T_j(C) adjacency from its faces
        Tadj = defaultdict(lambda: defaultdict(set))
        for f in faces:
            lv = sorted(d[x] for x in f)
            if lv[0] == lv[2]: continue                 # terminal face (or face at one level)
            j = lv[2]
            top = [x for x in f if d[x] == j][0]
            cid = comp[(j, top)]
            for a in f:
                for b in f:
                    if a != b: Tadj[cid][a].add(b)
        # pocket linings: for component C at level j+1, its lining = level-j neighbours
        lining = defaultdict(set)
        for v in V:
            for j in range(1, d[v] + 1):
                if j >= 2:
                    pass
            # lining of the component containing v at level d[v] (v introduced there)
        for (j, x), cid in comp.items():
            if d[x] == j:
                for y in adj[x]:
                    if d[y] == j - 1: lining[cid].add(y)
        parent = {v: min(y for y in adj[v] if d[y] == d[v] - 1) for v in V if v != r}
        def fixed_land(u, j):
            while d[u] > j: u = parent[u]
            return u
        down_memo = {}
        def downcone(u):                # vertex -> set reachable by strictly descending paths
            if u in down_memo: return down_memo[u]
            s = {u}; fr = {u}
            while fr:
                nf = set()
                for x in fr:
                    for y in adj[x]:
                        if d[y] == d[x] - 1 and y not in s: nf.add(y)
                s |= nf; fr = nf
            down_memo[u] = s; return s
        nonroot = [v for v in V if v != r]
        for _ in range(P):
            u, v = rng.sample(nonroot, 2)
            du, dv = d[u], d[v]
            true = bfs(adj, [(u, 0)]).get(v)
            # deepest common level
            k = 0
            for j in range(1, min(du, dv) + 1):
                if comp[(j, u)] == comp[(j, v)]: k = j
                else: break
            fixed = du + dv; best = du + dv           # via r
            Du, Dv = downcone(u), downcone(v)
            for j in range(1, k + 1):
                cid = comp[(j, u)]; T = Tadj[cid]
                x, y = fixed_land(u, j), fixed_land(v, j)
                dist = bfs(T, [(x, 0)])
                if y in dist: fixed = min(fixed, du - j + dist[y] + dv - j)
                xs = [(w, du - j) for w in Du if d[w] == j and w in T]
                dist = bfs(T, xs)
                for w in Dv:
                    if d[w] == j and w in dist: best = min(best, dist[w] + dv - j)
            # sibling pockets sharing a pass
            passr = fixed; haspass = False; reach = False
            if k < min(du, dv):
                c1, c2 = comp[(k + 1, u)], comp[(k + 1, v)]
                shared = lining[c1] & lining[c2]
                if shared:
                    haspass = True
                    if any(z in Du and z in Dv for z in shared):
                        reach = True
                        passr = min(passr, du + dv - 2 * k)
            # test 2: lowest ceiling
            lo = max(du, dv); h = lo
            while True:
                allowed = {w for w in V if d[w] <= h}
                if bfs(adj, [(u, 0)], allowed).get(v) == true: break
                h += 1
            rec.append(dict(g=gi, true=true, fixed=fixed, pass_=passr, best=best, k=k,
                            sib=k < min(du, dv), haspass=haspass, reach=reach,
                            lb=du + dv - 2 * k, high=h > lo, du=du, dv=dv))
        print('graph', gi, 'done', file=sys.stderr)
    json.dump(rec, open('route_morse_%s.json' % n, 'w'))

main()
