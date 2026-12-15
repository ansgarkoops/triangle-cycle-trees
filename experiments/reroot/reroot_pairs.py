# reroot_pairs.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Re-rooting study: depth changes between neighbouring roots.

For every triangulation with n vertices (enum_tri, or plantri's planar_code on stdin
with --plantri) and every root dart (r, v0), encode with tct.encode. Then compare
codes for neighbouring darts:
  same-r pairs : (r, v0) vs (r, v1)            -> only the order should change
  move pairs   : (r, v0) vs (v0, r)            -> root moves to a neighbour
and print summary statistics per n.

Usage:  python3 reroot_pairs.py 8
        plantri 12 | python3 reroot_pairs.py 12 --plantri
"""
import sys, os, difflib, statistics
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
import tct, enum_tri

def code_of(faces, r, v0):
    c = tct.encode(faces, r, v0)
    syms = ''.join(str(s) for s in c['syms'])
    # TC partition as sets of vertices, keyed by the TC's depth
    groups = {}
    for v, t in c['tc_of'].items():
        groups.setdefault(t, set()).add(v)
    tree = sorted((min(c['depth'][v] for v in g), tuple(sorted(g))) for g in groups.values())
    return syms, c['depth'], tree

def darts(faces):
    out = set()
    for f in faces:
        for i in range(3):
            out.add((f[i], f[(i + 1) % 3]))
    return sorted(out)

def changed_fraction(a, b):
    if not a and not b:
        return 0.0
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    same = sum(bl.size for bl in sm.get_matching_blocks())
    return 1 - same / max(len(a), len(b))

def study(graphs, n):
    move_depth, move_code, move_tree, same_code = [], [], [], []
    for faces in graphs:
        cache = {d: code_of(faces, *d) for d in darts(faces)}
        for (r, v0), (s, depth, tree) in cache.items():
            # move the root to the neighbour v0
            s2, depth2, tree2 = cache[(v0, r)]
            changed = sum(1 for v in depth if depth[v] != depth2[v])
            assert all(abs(depth[v] - depth2[v]) <= 1 for v in depth)   # Lemma 9
            move_depth.append(changed / len(depth))
            move_code.append(changed_fraction(s, s2))
            move_tree.append(len(set(tree) ^ set(tree2)) / max(1, len(tree) + len(tree2)))
            # same root, other start dart: tree must be identical (Theorem 8)
            for (r2, v1) in cache:
                if r2 == r and v1 != v0:
                    s3, d3, tree3 = cache[(r2, v1)]
                    assert tree3 == tree and d3 == depth
                    same_code.append(changed_fraction(s, s3))
                    break
    f = lambda xs: f"mean {statistics.mean(xs):.3f}  max {max(xs):.3f}"
    print(f"n={n}: {len(graphs)} graphs, {len(move_depth)} root moves")
    print(f"  depth changed (fraction of vertices): {f(move_depth)}")
    print(f"  code symbols changed on a root move:  {f(move_code)}")
    print(f"  TCs not shared after a root move:     {f(move_tree)}")
    print(f"  code symbols changed, same r other v0: {f(same_code)}")

if __name__ == '__main__':
    n = int(sys.argv[1])
    if '--plantri' in sys.argv:
        graphs = list(enum_tri.read_planar_code(sys.stdin.buffer))
    else:
        graphs = list(enum_tri.all_triangulations(n))
    study(graphs, n)
