import random, numpy as np, networkx as nx
from tct import encode
from gen import sphere_hull, flip_mix
from measure4 import final_bits, flag_bits
from test_all import augment, faces_of_maximal
rng = random.Random(4); nr = np.random.default_rng(4)
n = 5000
for base in ('uniform', 'delaunay'):
    f = sphere_hull(n, nr)
    if base == 'uniform': f = flip_mix(f, 60 * n, rng)
    E = {frozenset(e) for a, b, c in f for e in ((a, b), (b, c), (c, a))}
    for q in (1.0, 0.9, 0.7, 0.5):
        H = {e for e in E if rng.random() < q}
        code = encode(f, *rng.choice(f)[:2], H=H)
        g = sum(final_bits(code)) / n; fl = flag_bits(code) / n
        print(f"{base:8s} edges kept {q:.1f} ({len(H)/n:.2f} per vertex): triangulation {g:.2f} + flags {fl:.2f} = {g+fl:.2f} bits/vertex", flush=True)
# abstract graphs through Lemma 5
for name, H in (('grid 30x30', nx.grid_2d_graph(30, 30)), ('random tree 900', nx.random_labeled_tree(900, seed=2))):
    H = nx.convert_node_labels_to_integers(H)
    G = nx.Graph(H)
    # fast augmentation: Delaunay-free greedy is O(n^3); use planar embedding + face fan triangulation
    ok, emb = nx.check_planarity(G)
    import itertools
    changed = True
    while changed:
        changed = False
        seen = set()
        for u, v in list(emb.edges()):
            if (u, v) in seen: continue
            face = emb.traverse_face(u, v, mark_half_edges=seen)
            if len(face) > 3:
                # add a chord between two non-adjacent face vertices at distance 2 along the face
                for i in range(len(face)):
                    a, b, c = face[i], face[(i + 1) % len(face)], face[(i + 2) % len(face)]
                    if a != c and not G.has_edge(a, c):
                        G.add_edge(a, c); changed = True; break
                if changed: break
        if changed: ok, emb = nx.check_planarity(G); assert ok
    assert G.number_of_edges() == 3 * len(G) - 6
    f = faces_of_maximal(G)
    code = encode(f, *f[0][:2], H={frozenset(e) for e in H.edges()})
    m = len(H); g = sum(final_bits(code)) / m; fl = flag_bits(code) / m
    print(f"{name}: triangulation {g:.2f} + flags {fl:.2f} = {g+fl:.2f} bits/vertex", flush=True)
