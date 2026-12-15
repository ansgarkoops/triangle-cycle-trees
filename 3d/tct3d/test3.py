"""Round-trip tests: encode -> bits -> decode; identical complex, coverage, depth = BFS distance, context trace."""
import sys, random, time
import numpy as np
from gen3 import *
from tct3d import run
from model3 import Coder, CTX


def roundtrip(tets, root, mode='tct', order='label', gsel='maxval'):
    """returns (encoder info, coder).  Raises AssertionError on any failure."""
    ce = Coder(ctxfn=CTX[mode]); e = run(ce, tets, root, mode, order, gsel)
    cd = Coder(bits=ce.bits(), ctxfn=CTX[mode]); d = run(cd, None, None, mode, order, gsel)
    assert cd.rd.i == len(cd.rd.s), "decoder did not consume the whole code"
    assert d['tets'] == e['tets'], "decoded complex differs (decoder labels)"
    back = sorted(tuple(sorted(e['real'][v] for v in t)) for t in d['tets'])
    assert back == sorted(tuple(sorted(t)) for t in tets), "decoded complex differs from the input"
    assert cd.trace == ce.trace, "context trace differs"
    assert abs(cd.kt_total() - ce.kt_total()) < 1e-6
    assert len(e['real']) == len({v for t in tets for v in t}) and len(e['tets']) == len(tets)
    if mode in ('tct', 'flat'):
        dist = bfs_dist(tets, root[0])
        assert all(dist[e['real'][v]] == d['level'][v] for v in range(len(d['level']))), "depth != BFS distance"
    if mode == 'tct':
        assert sum(b['tets'] for b in e['blocks']) == len(tets) - 1
        bl = {b['id']: b for b in e['blocks']}
        assert all(b['parent'] is None or bl[b['parent']]['level'] == b['level'] - 1 for b in e['blocks'])
    return e, ce


def random_root(tets, rng):
    t = list(rng.choice(tets)); rng.shuffle(t); return tuple(t)


if __name__ == '__main__':
    rng = random.Random(5); nr = np.random.default_rng(5)
    quick = len(sys.argv) > 1 and sys.argv[1] == 'quick'
    cases = [('simplex4', simplex4())]
    cases += [('susp-octa (16-cell)', suspension(*octahedron()))]
    cases += [('susp-hull%d' % n, suspension(*hull_sphere(n, nr))) for n in (4, 5, 6, 12, 30, 80)]
    from torus3 import heegaard
    cases += [('heegaard%d,%d,%d' % x, heegaard(*x)[0]) for x in ((3, 3, 1), (3, 3, 5), (4, 3, 6), (4, 5, 8))]
    cases += [('join%d,%d' % (m, n), join_cycles(m, n)) for m, n in ((3, 3), (3, 4), (4, 4), (5, 7), (3, 20), (12, 12))]
    cases += [('cyclic%d' % n, cyclic4(n)) for n in (6, 7, 8, 12, 25)]
    cases += [('stacked%d' % n, stacked(n, rng)) for n in (6, 7, 8, 10, 20, 50, 200, 1000)]
    cases += [('flipmix%d' % n, flipmix(n, rng)) for n in (6, 7, 8, 10, 15, 30, 60, 150)]
    cases += [('grid%d' % m, grid(m)) for m in (1, 2, 3, 5)]
    cases += [('delaunay%d' % n, delaunay_ball(n, nr)) for n in (5, 6, 8, 12, 30, 100, 300, 1000)]
    if not quick:
        cases += [('delaunay%d#%d' % (n, s), delaunay_ball(n, np.random.default_rng(100 + s))) for n in (50, 200) for s in range(10)]
        cases += [('flipmix%d#%d' % (n, s), flipmix(n, random.Random(200 + s))) for n in (12, 40, 100) for s in range(10)]
        cases += [('stacked%d#%d' % (n, s), stacked(n, random.Random(300 + s))) for n in (12, 40) for s in range(10)]
    runs = 0; nt = 0; t0 = time.time(); allroots = 0; fb = 0
    from collections import defaultdict, Counter
    from analysis3 import summary, items_vs_pockets
    far = defaultdict(lambda: [0, 0]); pk = Counter()
    for name, T in cases:
        check_manifold(T)
        if len(T) <= 120:                         # every root flag up to the order of the three link vertices
            roots = [(t[i],) + t[:i] + t[i + 1:] for t in T for i in range(4)]; allroots += 1
        else:
            roots = [random_root(T, rng) for _ in range(3)]
        for root in roots:
            for mode in ('tct', 'flat', 'fifo', 'lifo', 'prio'):
                e, _ = roundtrip(T, root, mode); runs += 1; nt += len(T)
                if mode == 'tct':
                    fam = name.rstrip('0123456789#,').split('-')[0]
                    far[fam][0] += e['nE'] + e['nG'] + e['fallbackA']; far[fam][1] += len(T); fb += e['fallbackA']
                    c, lv = summary(T, root[0]); ok, tot = items_vs_pockets(e, lv)
                    pk['levels'] += tot; pk['levels with items = pockets'] += ok
                    for kk in ('pockets', 'sphere lining', 'genus>=1 lining', 'pinched lining'): pk[kk] += c[kk]
            e, _ = roundtrip(T, root, 'tct', 'walk', 'stack'); runs += 1; nt += len(T)
    print('complexes %d (all root flags on %d of them), round trips %d, tetrahedra coded %d, all checks passed, %.0f s'
          % (len(cases), allroots, runs, nt, time.time() - t0))
    print('fallback A symbols in tct mode:', fb)
    print('tct mode, non-ring symbols (E, G, A) per family: ' + ', '.join('%s %d/%d' % (k, v[0], v[1]) for k, v in sorted(far.items())))
    print('canonical pockets over all tct runs:', dict(pk))
