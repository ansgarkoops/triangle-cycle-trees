"""Full test suite.
  python3 test_all.py               exhaustive (n<=12) + random + general planar graphs
  plantri 11 | python3 test_all.py --plantri   same checks on plantri's planar_code output
"""
import sys, random, itertools, time
from collections import deque, Counter
import numpy as np
import networkx as nx
from tct import encode, decode, decode_general, third_map
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from enum_tri import all_triangulations, read_planar_code, A000109


def valid(faces):
    T = {}
    for a, b, c in faces:
        for e in ((a, b), (b, c), (c, a)):
            assert e not in T; T[e] = 1
    assert all((v, u) in T for (u, v) in T)
    n = len({v for f in faces for v in f}); assert len(faces) == 2 * n - 4
    return n


def bfs(faces, r):
    adj = {}
    for a, b, c in faces:
        for u, v in ((a, b), (b, c), (c, a)): adj.setdefault(u, set()).add(v)
    d = {r: 0}; q = deque([r])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    return d


def check_triangulation(faces, r, v0, two_pass=True):
    code = encode(faces, r, v0, check_two_pass=two_pass)
    dec = decode(code); lab = code['label']
    assert {frozenset(lab[v] for v in f) for f in faces} == {frozenset(f) for f in dec}, "decode mismatch"
    assert decode.ctx == code['ctx'], "context model not decoder-reproducible"
    dist = bfs(faces, r)
    assert all(code['depth'][v] == dist[v] for v in dist), "depth != BFS distance"
    for got, ref in code['two_pass']:
        assert got == ref, "one-pass order differs from literal two-pass discovery"
    # Lemma 6: inner chords = edges across consecutive depths, one per TC face;
    # same-depth edges join vertices of the same TC
    dep, tc = code['depth'], code['tc_of']
    E = {frozenset(e) for f in faces for e in itertools.combinations(f, 2)}
    cross = sum(1 for e in E if abs(dep[min(e)] - dep[max(e)]) == 1)
    assert all(abs(dep[a] - dep[b]) <= 1 for a, b in map(tuple, E))
    assert cross == code['stats']['tcfaces'], "inner chords != TC faces"
    assert all(tc[a] == tc[b] for a, b in map(tuple, E) if dep[a] == dep[b] and dep[a] > 0), "same-depth edge across TCs"
    return code


def mirror(faces): return [(a, c, b) for a, b, c in faces]


def exhaustive(nmax, all_darts_upto=11):
    rng = random.Random(0)
    for n in range(4, nmax + 1):
        t = time.time(); tris = all_triangulations(n)
        assert len(tris) == A000109[n]
        runs = 0
        for f in tris:
            for g in (f, mirror(f)):
                T = third_map(g)
                darts = list(T) if n <= all_darts_upto else rng.sample(list(T), 6)
                for (r, v0) in darts:
                    check_triangulation(g, r, v0); runs += 1
        print(f"  n={n:2d}: {len(tris):5d} triangulations (= plantri), {runs:6d} rooted runs OK  [{time.time()-t:.0f}s]", flush=True)


def randomized():
    rng = random.Random(1); nr = np.random.default_rng(1); cnt = Counter()
    for _ in range(200):
        n = rng.choice([20, 50, 150, 400]); kind = rng.choice(['delaunay', 'flip', 'stacked'])
        f = sphere_hull(n, nr)
        if kind == 'flip': f = flip_mix(f, 30 * n, rng)
        if kind == 'stacked': f = stacked(n, rng)
        check_triangulation(f, *rng.choice(f)[:2]); cnt[kind] += 1
    for m in (2, 3, 10, 60):
        check_triangulation(nested_triangles(m), 0, 1); cnt['nested'] += 1
    print("  random:", dict(cnt), "OK")


# ---------------------------------------------------------- general planar graphs
def faces_of_maximal(G):
    ok, emb = nx.check_planarity(G)
    assert ok
    seen, faces = set(), []
    for u, v in emb.edges():
        if (u, v) in seen: continue
        f = emb.traverse_face(u, v, mark_half_edges=seen)
        assert len(f) == 3
        faces.append(tuple(f))
    try: valid(faces)
    except AssertionError: faces = mirror(faces); valid(faces)
    return faces


def augment(H, rng):
    """Lemma 5: add edges until maximal planar (greedy, planarity-checked)"""
    G = nx.Graph(H); nodes = list(G)
    pairs = [(u, v) for u, v in itertools.combinations(nodes, 2) if not G.has_edge(u, v)]
    rng.shuffle(pairs)
    for u, v in pairs:
        G.add_edge(u, v)
        if not nx.check_planarity(G)[0]: G.remove_edge(u, v)
    assert G.number_of_edges() == 3 * len(nodes) - 6
    return G


def check_general(H, rng, faces=None):
    """encode H via a triangulation G of H plus one presence bit per edge"""
    Hedges = {frozenset(e) for e in H.edges()}
    if faces is None: faces = faces_of_maximal(augment(H, rng))
    r, v0, _ = rng.choice(faces)
    code = encode(faces, r, v0, H=Hedges)
    assert len(code['flags']) == 3 * len(H) - 6
    verts, keep, _ = decode_general(code)
    lab = code['label']
    assert verts == {lab[v] for v in H.nodes()}
    assert keep == {frozenset(lab[v] for v in e) for e in Hedges}, "general decode mismatch"
    return code


def general_tests():
    rng = random.Random(2); cnt = Counter()
    # 1) every graph in the networkx atlas (all graphs with <= 7 vertices), planar, n >= 3
    for H in nx.graph_atlas_g():
        if len(H) >= 3 and nx.check_planarity(H)[0]:
            check_general(H, rng); cnt['atlas (all <=7 vertices)'] += 1
    # 2) embedded subgraphs of random triangulations (embedding preserved)
    nr = np.random.default_rng(3)
    for _ in range(150):
        n = rng.choice([10, 40, 150]); f = flip_mix(sphere_hull(n, nr), 20 * n, rng)
        E = {frozenset(e) for a, b, c in f for e in ((a, b), (b, c), (c, a))}
        q = rng.choice([0.0, 0.2, 0.5, 0.8, 1.0])
        H = nx.Graph(); H.add_nodes_from(range(n)); H.add_edges_from(tuple(e) for e in E if rng.random() < q)
        check_general(H, rng, faces=f); cnt['embedded subgraphs'] += 1
    # 3) abstract planar families, augmented by Lemma 5
    fam = [nx.random_labeled_tree(30, seed=1), nx.grid_2d_graph(5, 6), nx.cycle_graph(25),
           nx.disjoint_union(nx.complete_graph(4), nx.path_graph(7)), nx.empty_graph(9),
           nx.star_graph(12), nx.wheel_graph(11), nx.ladder_graph(10), nx.petersen_graph().subgraph(range(8)).copy()]
    for H in fam:
        H = nx.convert_node_labels_to_integers(H)
        if nx.check_planarity(H)[0]:
            check_general(H, rng); cnt['planar families'] += 1
    print("  general planar graphs:", dict(cnt), "OK")


if __name__ == '__main__':
    if '--plantri' in sys.argv:
        k = 0
        for f in read_planar_code(sys.stdin.buffer):
            valid(f)
            for g in (f, mirror(f)):
                for (r, v0) in third_map(g): check_triangulation(g, r, v0); k += 1
        print("plantri input:", k, "rooted runs OK"); sys.exit()
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    print("exhaustive triangulations, every root dart, both orientations:")
    exhaustive(nmax)
    randomized()
    general_tests()
    print("ALL TESTS PASSED")
