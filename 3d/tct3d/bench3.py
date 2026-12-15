"""Results tables: 3D TCT vs ablation vs cut-border baselines, same estimator; every run is a verified round trip."""
import sys, random, time
import numpy as np
from gen3 import family, check_manifold
from test3 import roundtrip, random_root
from analysis3 import summary, items_vs_pockets

MODES = ('tct', 'flat', 'fifo', 'lifo', 'prio')


def bench(fam, n, seeds):
    rows = []
    for seed in seeds:
        T = family(fam, n, seed); nv = check_manifold(T); N = len(T)
        root = random_root(T, random.Random(seed)); r = dict(N=N, n=nv)
        for mode in MODES:
            e, c = roundtrip(T, root, mode)
            r[mode] = c.kt_total() / N; r[mode + '_p'] = c.pbits / N
            if mode == 'tct':
                r.update(fN=e['nN'] / N, fR=e['nR'] / N, fE=e['nE'] / N, fG=e['nG'] / N, A=e['fallbackA'],
                         blocks=len(e['blocks']), parts={k: v / N for k, v in c.kt.items()})
                cs, lv = summary(T, root[0]); ok, tot = items_vs_pockets(e, lv)
                r.update(depth=cs['depth'], pockets=cs['pockets'], sph=cs['sphere lining'], gen=cs['genus>=1 lining'],
                         pin=cs['pinched lining'], lev_ok=ok, lev=tot)
        rows.append(r)
    return rows


if __name__ == '__main__':
    spec = sys.argv[1:] or ['delaunay:1000,3000,10000:3', 'grid:1000,8000:1', 'stacked:1000,10000:3', 'flipmix:1000,3000:3',
                            'susp:1000:3', 'cyclic:60:1', 'join:200:1']
    print('| family | n | N tets | TCT prefix | TCT KT | flat KT | FIFO KT | LIFO KT | prio KT | TCT KT bits/vertex | FIFO prefix |')
    print('|---|---|---|---|---|---|---|---|---|---|---|')
    extra = []
    for sp in spec:
        fam, ns, k = sp.split(':')
        for n in ns.split(','):
            t0 = time.time(); rows = bench(fam, int(n), range(1, int(k) + 1))
            m = lambda key: float(np.mean([r[key] for r in rows]))
            print('| %s | %d | %d | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f | %.2f | %.3f |' % (
                fam, m('n'), m('N'), m('tct_p'), m('tct'), m('flat'), m('fifo'), m('lifo'), m('prio'),
                m('tct') * m('N') / m('n'), m('fifo_p')), flush=True)
            extra.append('| %s | %d | %d | %.1f | %.1f | %.2f | %.2f | %d | %d | %d | %d | %d | %d | %d/%d | %.0f s |' % (
                fam, m('n'), len(rows), 100 * m('fN'), 100 * m('fR'), 100 * m('fE'), 100 * m('fG'), sum(r['A'] for r in rows),
                m('depth'), sum(r['pockets'] for r in rows), sum(r['sph'] for r in rows), sum(r['gen'] for r in rows),
                sum(r['pin'] for r in rows), sum(r['lev_ok'] for r in rows), sum(r['lev'] for r in rows), time.time() - t0))
    print()
    print('| family | n | runs | N % | R % | E % | G % | A count | depth | pockets | sphere linings | genus>=1 | pinched | levels with items = pockets | time |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    print('\n'.join(extra))
