# rate.py  version 1.0  (2026-12-09: distance growth per face along long TC words vs i.i.d. and alternating words)
import random, numpy as np
from tct_rec import encode
from gen import sphere_hull, flip_mix
def sweep(w):
    dp, dc = 0, 1
    for b in w:
        m = min(dp, dc) + 1
        if b == '0': dp = m
        else: dc = m
    return min(dp, dc)
rnd = random.Random(1)
for q in (0.5, 0.6, 0.7):
    w = ''.join('1' if rnd.random() < q else '0' for _ in range(10**6))
    print('iid q=%.1f  rate %.4f  formula %.4f' % (q, sweep(w) / len(w), q*(1-q)/(1-q*(1-q))))
print('alternating rate', sweep('01' * 500000) / 10**6)
rng = np.random.default_rng(3); prng = random.Random(3); rows = []
for n in (1000, 3000):
    for s in range(4):
        f = sphere_hull(n, rng)
        for kind in ('delaunay', 'uniform'):
            ff = f if kind == 'delaunay' else flip_mix(f, 30 * n, prng)
            REC = {}; a, b, c = ff[0]; encode(ff, a, b, REC=REC)
            words = {}
            for _, t, k in REC['faces']:
                if k in '01': words.setdefault(t, []).append(k)
            for t, w in words.items():
                if t and len(w) >= 60:
                    w = ''.join(w); q = w.count('1') / len(w)
                    rows.append((kind, len(w), sweep(w) / len(w), q))
for kind in ('delaunay', 'uniform'):
    R = np.array([(L, r, q) for k, L, r, q in rows if k == kind])
    print(kind, 'TCs', len(R), 'faces-weighted rate %.3f' % (np.sum(R[:,0]*R[:,1]) / R[:,0].sum()), 'range %.3f-%.3f' % (R[:,1].min(), R[:,1].max()), 'share of 1s %.2f' % np.mean(R[:,2]))
