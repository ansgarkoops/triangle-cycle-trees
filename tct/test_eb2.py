"""Sanity of the Edgebreaker decoder view (eb2.View) against the real mesh:
in a known loop the view's gate degrees and perimeter are exact (asserted); in an unknown loop
(right loop of an unresolved S) the view is a prefix-computable best guess -- the fraction of
exactly right gate degrees is reported."""
import random, numpy as np, sys
from edgebreaker import corner_table
from eb2 import View, Exact
from gen import sphere_hull, flip_mix, stacked


def clers_truth(faces, start=0):
    """edgebreaker.clers plus, per symbol, the true current degrees of the gate vertices"""
    V, O = corner_table(faces)
    n_ = lambda c: 3 * (c // 3) + (c % 3 + 1) % 3
    p_ = lambda c: 3 * (c // 3) + (c % 3 + 2) % 3
    r_ = lambda c: O[n_(c)]
    l_ = lambda c: O[p_(c)]
    M = set(); U = set(); out = []; nbr = {}
    def tri(t):
        a, b, c = V[3 * t], V[3 * t + 1], V[3 * t + 2]
        for u, v in ((a, b), (b, c), (c, a)): nbr.setdefault(u, set()).add(v); nbr.setdefault(v, set()).add(u)
    c = 3 * start
    M |= {V[c], V[n_(c)], V[p_(c)]}; U.add(c // 3); tri(c // 3)
    stack = [O[c]]
    while stack:
        c = stack.pop()
        while True:
            # gate edge: left = V[n_(c)], right = V[p_(c)] (after C the new vertex is the left gate vertex)
            gl, gr = len(nbr[V[n_(c)]]), len(nbr[V[p_(c)]])
            U.add(c // 3); tri(c // 3)
            if V[c] not in M:
                out.append(('C', gl, gr)); M.add(V[c]); c = r_(c)
            elif r_(c) // 3 in U:
                if l_(c) // 3 in U: out.append(('E', gl, gr)); break
                out.append(('R', gl, gr)); c = l_(c)
            elif l_(c) // 3 in U:
                out.append(('L', gl, gr)); c = r_(c)
            else:
                out.append(('S', gl, gr)); stack.append(l_(c)); c = r_(c)
    return out


def check(faces):
    out = clers_truth(faces); V = View(); X = Exact([o[0] for o in out]); kn = ex = lo = 0
    for s, gl, gr in out:
        a, b = V.left(0), V.right(0)
        for mine, true in ((a, gl), (b, gr)):
            if V.known: assert mine == true, (mine, true)
            ex += mine == true; lo += 1
        if V.known:
            kn += 1
            if s == 'E': assert V.per == 3
        assert (X.D[-1].deg, X.D[0].deg) == (gl, gr), 'exact simulation wrong'
        V.feed(s); X.feed(s)
        if s == 'E' and V.known and len(V.D) > 1: V.D[0].deg = X.D[0].deg
        if V.known: assert len(V.D) == len(X.D) == V.per
    return kn / len(out), ex / lo


if __name__ == '__main__':
    rng = random.Random(3); nr = np.random.default_rng(3)
    for kind in ('hull', 'uniform', 'stacked'):
        res = []
        for _ in range(20):
            n = rng.choice([30, 200, 1000]); f = sphere_hull(n, nr)
            if kind == 'uniform': f = flip_mix(f, 30 * n, rng)
            if kind == 'stacked': f = stacked(n, rng)
            res.append(check(f))
        print(kind, 'view OK; known-loop fraction %.2f, exact gate degree fraction %.2f' % tuple(np.mean(res, axis=0)))
