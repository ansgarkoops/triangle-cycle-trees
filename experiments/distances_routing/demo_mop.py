# demo_mop.py  version 1.0  (2026-11-28)
"""Draw M(T) for a few TCs of a 600-vertex graph, plus the graph itself. Run: python3 demo_mop.py"""
from tct_viz import *
from mop import relation_graph, draw_mop

f, P = hull_graph(600, seed=5); r, v0, _ = f[0]
info = analyse(f, r, v0)
W = info['code']['rec']['walks']
for t in sorted(W, key=lambda t: len(W[t]))[-3:]:            # the three longest childside walks
    M = relation_graph(info, t)
    print('TC', t, 'address', repr(info['tc_address'][t]), 'occurrences', len(M['occ']),
          'Y', len(M['Y']), 'Z', len(M['Z']), 'backtrack', len(M['back']),
          'cells', {k: sum(1 for c in M['cells'] if c[1] == k) for k in ('T', 'P3', 'P')})
    draw_mop(M, out=f'mop_tc{t}.png')
plot(f, sphere_layout(P, r, f), info, color='tc', walks=True, size=8, out='graph600.png')
