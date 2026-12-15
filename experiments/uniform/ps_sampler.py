# ps_sampler.py  version 1.0  (2026-11-29)
"""Exact uniform random triangulations (maximal planar graphs) via the Poulalhon-Schaeffer bijection
(Algorithmica 46, 2006): a uniform plane tree with m nodes, each carrying two leaves, is closed into a
uniform rooted triangulation with m + 2 vertices.

  sample(N, rng) -> list of oriented faces (a, b, c) on vertices 0..N-1, N >= 4

Steps: (1) uniform code word of length 4m-2 with m-1 ones (+3 / -1 steps), rotated by the cycle lemma to one
of its two valid rotations; (2) decode into the tree; (3) partial closure: every pattern
  inner side v->v', inner side v'->v'', leaf at v''   becomes triangle (v, v', v'') and side v->v'';
(4) complete closure: the two places where two leaves follow each other split the remaining leaves into
two runs, merged into new vertices v1 and v2, plus the edge v1-v2."""
import random


def _word(m, rng):
    L = 4 * m - 2
    ones = set(rng.sample(range(L), m - 1))
    w = [1 if i in ones else 0 for i in range(L)]
    s, S = 0, []
    for x in w:
        S.append(s); s += 3 if x else -1
    # rotation starting at k is valid iff every proper prefix stays above -2
    mn = min(S); cands = [k for k in range(L) if S[k] <= mn + 1]
    good = []
    for k in cands:
        t, ok = 0, True
        for j in range(L - 1):
            t += 3 if w[(k + j) % L] else -1
            if t <= -2: ok = False; break
        if ok: good.append(k)
        if len(good) == 2: break
    k = rng.choice(good)
    return w[k:] + w[:k]


def _tree_contour(w, m):
    """decode; return the contour as tokens ('e', a, b) for an inner-edge side a->b, ('L', a) for a leaf at a.
    The root leaf hangs at node 0 and is listed first."""
    toks = [('L', 0)]
    stack = [[0, 2]]          # node, zeros still to read (top node: one leaf + final step)
    nxt = 1
    for x in w:
        node = stack[-1]
        if x == 1:
            c = nxt; nxt += 1
            toks.append(('e', node[0], c)); stack.append([c, 3])
        else:
            node[1] -= 1
            if node[1] == 0:
                stack.pop()
                if stack: toks.append(('e', node[0], stack[-1][0]))
            else:
                toks.append(('L', node[0]))
    assert nxt == m and not stack
    return toks


def sample(N, rng=None):
    rng = rng or random.Random()
    m = N - 2
    toks = _tree_contour(_word(m, rng), m)
    faces = []
    # partial closure on a cyclic doubly linked list
    T = len(toks); nx = [(i + 1) % T for i in range(T)]; pv = [(i - 1) % T for i in range(T)]
    alive = T; p = 0; idle = 0
    while idle <= alive + 3:
        a = pv[pv[p]]; b = pv[p]
        ta, tb, tc = toks[a], toks[b], toks[p]
        if alive >= 3 and ta[0] == 'e' and tb[0] == 'e' and tc[0] == 'L' and tb[2] == tc[1] and ta[2] == tb[1]:
            v, v1, v2 = ta[1], ta[2], tb[2]
            faces.append((v, v1, v2))
            toks[a] = ('e', v, v2)
            for d in (b, p):            # unlink b and p
                nx[pv[d]] = nx[d]; pv[nx[d]] = pv[d]
            alive -= 2; p = nx[a]; idle = 0
            p = pv[p] if alive > 3 else p   # step back so the new side can be reused
            continue
        p = nx[p]; idle += 1
    # remaining cyclic contour
    start = p; seq = []
    q = start
    while True:
        seq.append(toks[q]); q = nx[q]
        if q == start: break
    K = len(seq)
    pairs = [i for i in range(K) if seq[i][0] == 'L' and seq[(i + 1) % K][0] == 'L']
    assert len(pairs) == 2, ('expected two leaf pairs', len(pairs))
    v1, v2 = N - 2, N - 1
    # leaves from l1 (second of pair 0) to l2' (first of pair 1) -> v1 ; the rest -> v2
    i0, i1 = pairs
    tgt = {}
    j = (i0 + 1) % K
    while True:
        if seq[j][0] == 'L': tgt[j] = v1
        if j == i1: break
        j = (j + 1) % K
    for j in range(K):
        if seq[j][0] == 'L' and j not in tgt: tgt[j] = v2
    # faces of the complete closure: between consecutive leaves
    leaves = [j for j in range(K) if seq[j][0] == 'L']
    for t, j in enumerate(leaves):
        k = leaves[(t + 1) % len(leaves)]
        X, Y = tgt[j], tgt[k]
        path = [seq[j][1]]
        q = (j + 1) % K
        while q != k:
            path.append(seq[q][2]); q = (q + 1) % K
        if X == Y:
            assert len(path) == 2, 'leaf runs should alternate with single sides'
            faces.append((X, path[0], path[1]))
        else:
            assert len(path) == 1
            faces.append((X, path[0], Y))
    return faces


def check(faces, N):
    """valid simple triangulation of the sphere: every dart once, Euler, no multi-edges"""
    darts = {}
    for a, b, c in faces:
        for x, y in ((a, b), (b, c), (c, a)):
            assert (x, y) not in darts, ('dart twice', x, y)
            darts[(x, y)] = 1
    for x, y in darts: assert (y, x) in darts, ('unpaired', x, y)
    E = len(darts) // 2
    assert len(faces) == 2 * N - 4 and E == 3 * N - 6
    assert len({frozenset(d) for d in darts}) == E
    assert len({v for f in faces for v in f}) == N
    return True
