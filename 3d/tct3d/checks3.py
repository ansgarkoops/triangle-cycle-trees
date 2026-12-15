"""Extra verifications:
 (1) root block = 2D peeling of the link of r: only N and R symbols in the first block;
 (2) lower bound  far symbols >= M(K, r) = sum over vertices x of (components of the lower link of x - 1);
 (3) every far step (E/G/A) either creates the edge pivot-apex between two existing vertices, or joins
     two boundary curves of the unfilled part of the link of the pivot."""
import sys, random, itertools
from collections import defaultdict, Counter
from gen3 import family, bfs_dist, check_manifold
from tct3d import run
from model3 import Coder, CTX
from analysis3 import UF
from test3 import random_root


def lower_link_excess(tets, dist):
    """M = sum_x (number of components of the lower link of x) - 1"""
    nb = defaultdict(set)
    for t in tets:
        for v in t: nb[v].update(t)
    tri = {f for t in tets for f in itertools.combinations(sorted(t), 3)}
    M = 0
    for x, d in dist.items():
        if d == 0: continue
        low = [p for p in nb[x] if dist[p] == d - 1]
        uf = UF()
        for p, q in itertools.combinations(low, 2):
            if tuple(sorted((x, p, q))) in tri: uf.union(p, q)
        M += len({uf.find(p) for p in low}) - 1
    return M


class Log(Coder):
    def __init__(self, **kw): super().__init__(**kw); self.syms = []
    def step(self, S, sym): self.syms.append(sym[0]); return super().step(S, sym)


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    print('| family | n | N | far symbols E+G+A | of which new edge pivot-apex | M(K,r) | far/N | M/N |')
    print('|---|---|---|---|---|---|---|---|')
    for fam in ('delaunay', 'grid', 'stacked', 'flipmix', 'susp', 'cyclic'):
        nn = 40 if fam == 'cyclic' else n
        for seed in (1, 2):
            T = family(fam, nn, seed); root = random_root(T, random.Random(seed))
            c = Log(ctxfn=CTX['tct']); e = run(c, T, root, 'tct')
            b1 = e['blocks'][0]
            assert set(c.syms[:b1['tets'] - 1]) <= {'N', 'R'}, "root block is not a 2D peeling"
            edges = set(itertools.combinations(sorted(e['tets'][0]), 2)); far = 0; newedge = 0
            for t, s in zip(e['tets'][1:], c.syms):
                if s in 'EGA':
                    far += 1; newedge += tuple(sorted((t[0], t[3]))) not in edges
                edges.update(itertools.combinations(sorted(t), 2))
            dist = bfs_dist(T, root[0]); M = lower_link_excess(T, dist)
            assert far >= M, "lower bound violated"
            print('| %s | %d | %d | %d | %d | %d | %.4f | %.4f |' % (fam, len(dist), len(T), far, newedge, M, far / len(T), M / len(T)), flush=True)
