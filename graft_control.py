# graft_control.py  version 1.1  (2026-12-30): control run for graft_test.py: glues the filling with its lining shifted by one position (p0 to p1), which should change the tree
# (otherwise identical to graft_test.py 1.0; version 1.0 of this file still carried graft_test.py's header)
"""Usage: python3 graft_control.py n trials seed
Take two random triangulations A, B (sample_<n>_faces.json, roots from sample_<n>.json). Pick a pocket P of A and a
pocket Q of B with the same lining length. Replace the faces inside P by those inside Q, identifying Q's lining with
P's lining position by position (p0 to p0, in lining order). Re-encode with A's root and compare the TC tree with A's
tree in which the subtree at P is replaced by B's subtree at Q."""
import sys, json, random
import tct_graft as tg

def tree(code):
    recs = code['tcrec']
    nodes = [dict(rec=recs[0], ch=[])]
    for rec in recs[1:]: nodes.append(dict(rec=rec, ch=[]))
    ptr = 1
    for nd in nodes:
        nch = nd['rec'][2]
        nd['ch'] = nodes[ptr:ptr + nch]; ptr += nch
    assert ptr == len(nodes)
    return nodes

def shape(nd):          # lining length, word, children (vertex names dropped)
    r = nd['rec']
    return (r[0], r[1] if len(r) > 2 and isinstance(r[1], str) else None, tuple(shape(c) for c in nd['ch']))

def replaced(nd, target, sub):
    if nd is target: return shape(sub)
    r = nd['rec']
    return (r[0], r[1] if isinstance(r[1], str) else None, tuple(replaced(c, target, sub) for c in nd['ch']))

def main():
    n, trials, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    F = json.load(open('sample_%s_faces.json' % n))
    roots = [row['root'] for row in json.load(open('sample_%s.json' % n))['rows']]
    rng = random.Random(seed)
    ok = bad = skipped = 0; byl = {}
    for t in range(trials):
        ia, ib = rng.sample(range(len(F)), 2)
        A = [tuple(f) for f in F[ia]]; B = [tuple(f) for f in F[ib]]
        ca = tg.encode(A, *roots[ia]); cb = tg.encode(B, *roots[ib])
        na, nb = tree(ca), tree(cb)
        bylen = {}
        for nd in nb[1:]: bylen.setdefault(nd['rec'][0], []).append(nd)
        cand = [nd for nd in na[1:] if nd['rec'][0] in bylen]
        if not cand: skipped += 1; continue
        pa = rng.choice(cand); pb = rng.choice(bylen[pa['rec'][0]])
        P, leftA = pa['rec'][4], pa['rec'][5]; Q, leftB = pb['rec'][4], pb['rec'][5]
        TA, TB = tg.third_map(A), tg.third_map(B)
        c0a = TA[(P[1], P[0])] if leftA else TA[(P[0], P[1])]
        c0b = TB[(Q[1], Q[0])] if leftB else TB[(Q[0], Q[1])]
        inA = tg.pocket_faces(TA, list(P), c0a); inB = tg.pocket_faces(TB, list(Q), c0b)
        big = max(max(f) for f in A) + 1
        ren = {Q[i]: P[(i + 1) % len(P)] for i in range(len(Q))}
        def m(v):
            if v not in ren: ren[v] = big + len(ren)
            return ren[v]
        newF = [f for f in A if frozenset(f) not in inA] + [tuple(m(v) for v in f) for f in B if frozenset(f) in inB]
        # orientation check: every dart once
        darts = [(f[i], f[(i + 1) % 3]) for f in newF for i in range(3)]
        if len(set(darts)) != len(darts):
            # the two pockets are traversed with opposite orientation: mirror B's filling
            newF = [f for f in A if frozenset(f) not in inA] + [tuple(m(v) for v in f[::-1]) for f in B if frozenset(f) in inB]
            darts = [(f[i], f[(i + 1) % 3]) for f in newF for i in range(3)]
        assert len(set(darts)) == len(darts), 'orientation'
        edges = {frozenset(d) for d in darts}
        assert len(edges) * 2 == len(darts), 'not simple'
        cn = tg.encode(newF, *roots[ia])
        got = shape(tree(cn)[0]); want = replaced(na[0], pa, pb)
        L = pa['rec'][0]; byl[L] = byl.get(L, 0) + 1
        if got == want: ok += 1
        else: bad += 1; print('MISMATCH trial', t, 'lining', L)
    print('grafts', ok + bad, 'equal', ok, 'differ', bad, 'skipped', skipped, 'by lining length', dict(sorted(byl.items())))
main()
