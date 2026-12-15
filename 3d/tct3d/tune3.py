"""tuning on SEPARATE meshes (seed 777): contexts of the 'N?' decision, pivot order, gate selection"""
import sys, random
from gen3 import family
from tct3d import run
import model3
from model3 import Coder, CTX
from test3 import random_root
n = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
def c0(S): return (S.fR[0][:3] if S.nR else None, S.fE[0][:2] if S.nE else None, S.val[0], min(S.val[1], 4), min(S.deg[S.p], 23) // 4)
def c1(S): return c0(S) + ((S.level[S.a] - S.k) + (S.level[S.b] - S.k),)
def c2(S): return (S.fR[0][:3] if S.nR else None, S.fE[0][:2] if S.nE else None, S.val[0], min(S.val[1], 4), min(S.hole, 9))
def c3(S): return (S.fR[0][:3] if S.nR else None, S.val[0], min(S.val[1], 4), min(S.deg[S.p], 23) // 4, min(S.hole, 11) // 2)
def c4(S): return (S.fR[0][:3] if S.nR else None, S.nE > 0, S.val[0], min(S.val[1], 4), min(S.deg[S.p], 23) // 4, min(S.vab, 3))
def c5(S): return (S.fR[0][:3] if S.nR else None, S.val[0], min(S.val[1], 4), min(S.ntet[S.p], 31) // 4, S.prev == 'N')
def b1(S): return (S.fR[0][:3] if S.nR else None, S.fE[0][:2] if S.nE else None, S.val[0], min(S.val[1], 4), min(S.vab, 4))
def b2(S): return (S.fR[0][:3] if S.nR else None, S.nE > 0, S.val[0], min(S.val[1], 4), min(S.vab, 4), min(min(S.deg[S.p], S.deg[S.a], S.deg[S.b]), 23) // 4)
V = [('tct', 'walk', 'maxval', c0), ('tct', 'walk', 'maxval', c1), ('tct', 'walk', 'maxval', c2), ('tct', 'walk', 'maxval', c3),
     ('tct', 'walk', 'maxval', c4), ('tct', 'walk', 'maxval', c5), ('tct', 'label', 'maxval', c0), ('flat', 'walk', 'maxval', c0),
     ('fifo', 'walk', '', CTX['fifo']), ('fifo', 'walk', '', b1), ('fifo', 'walk', '', b2), ('prio', 'walk', '', CTX['fifo']), ('prio', 'walk', '', b1), ('prio', 'walk', '', b2)]
tot = [0] * len(V)
for fam in ('delaunay', 'flipmix', 'grid', 'stacked'):
    T = family(fam, n, 777); root = random_root(T, random.Random(777)); N = len(T)
    for i, (mode, order, gsel, cf) in enumerate(V):
        c = Coder(ctxfn=cf); e = run(c, T, root, mode, order, gsel or 'stack'); tot[i] += c.kt_total() / N
        print('%-8s %-4s %-5s %-6s %-8s prefix %.3f kt %.3f  [%s]' % (fam, mode, order, gsel, cf.__name__, c.pbits / N, c.kt_total() / N,
              ' '.join('%s=%.3f' % (k, v / N) for k, v in sorted(c.kt.items()))), flush=True)
print('sum over families:', ' '.join('%s/%s/%s=%.3f' % (v[0], v[1][0], v[3].__name__, t) for v, t in zip(V, tot)))
