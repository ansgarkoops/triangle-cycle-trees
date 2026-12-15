"""bits per tetrahedron / per vertex: 3D TCT vs flat star completion vs cut-border baselines (same estimator)."""
import sys, random, time
import numpy as np
from gen3 import family, check_manifold
from tct3d import run
from model3 import Coder, CTX
from test3 import roundtrip, random_root


def measure(T, root, mode, order='walk', verify=True):
    if verify: e, c = roundtrip(T, root, mode, order)
    else:
        c = Coder(ctxfn=CTX[mode]); e = run(c, T, root, mode, order)
    c0 = Coder(ctxfn=CTX[mode], use_ctx=False); run(c0, T, root, mode, order)
    N = len(T)
    return dict(prefix=c.pbits / N, kt=c.kt_total() / N, kt0=c0.kt_total() / N, N=N, n=len(e['real']),
                fN=e['nN'] / N, fR=e['nR'] / N, fE=e['nE'] / N, fG=e['nG'] / N, A=e['fallbackA'],
                parts={k: v / N for k, v in c.kt.items()}, blocks=len(e.get('blocks', [])),
                depth=max(e['level']))


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    fams = sys.argv[2].split(',') if len(sys.argv) > 2 else ['delaunay', 'grid', 'stacked', 'flipmix']
    modes = sys.argv[3].split(',') if len(sys.argv) > 3 else ['tct', 'flat', 'fifo', 'lifo']
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    print('family n N mode | prefix kt(no ctx) kt(ctx) bits/tet | kt bits/vertex | N% R% E% G% A | depth blocks')
    for fam in fams:
        T = family(fam, n, seed); nv = check_manifold(T); rng = random.Random(seed)
        root = random_root(T, rng)
        for mode in modes:
            t0 = time.time(); m = measure(T, root, mode)
            print('%-8s %6d %7d %-4s | %6.3f %6.3f %6.3f | %7.3f | %5.1f %5.1f %5.2f %5.2f %d | %d %d   [%s] %.0fs' % (
                fam, nv, m['N'], mode, m['prefix'], m['kt0'], m['kt'], m['kt'] * m['N'] / nv,
                100 * m['fN'], 100 * m['fR'], 100 * m['fE'], 100 * m['fG'], m['A'], m['depth'], m['blocks'],
                ' '.join('%s=%.3f' % kv for kv in sorted(m['parts'].items())), time.time() - t0), flush=True)
