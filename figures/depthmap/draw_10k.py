# draw_10k.py  version 1  (2026-12-13)  (was draw_biggie.py version 6)
"""Static PNG in the style of the original 10,000-vertex picture: faces coloured by level (light to dark through several hues), no edges except
thin base edges (leave them out with --no-base), TC tree alongside in the same colours.
--mop=white|black|grey|comp colours the MOP faces without children (terminal faces): plain white, black or
grey, or comp = the complementary colour (hue turned 180 degrees) of their own TC's level colour.
--mop-white is kept as a shorthand for --mop=white.
--graph=file.pkl names the graph file (faces, r, v0); default data/original10k_graph.pkl.
--title="..." replaces the first part of the title (before ', root layer left out'); the original picture
used --title="Biggie: random triangulation, 10,000 vertices".
Usage: python draw_10k.py layout.pkl out.png [--graph=g.pkl] [--no-base] [--mop=white|black|grey|comp] [--title=...]"""
import sys, pickle; sys.path.insert(0, '.')
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
from tct_viz import analyse
from tct_area import base_edges, _tree_axes

lay, out = sys.argv[1], sys.argv[2]
f, r, v0 = pickle.load(open(next((a[8:] for a in sys.argv if a.startswith('--graph=')), 'data/original10k_graph.pkl'), 'rb')); info = analyse(f, r, v0)
V, F, bnd, anchor, X, Y = pickle.load(open(lay, 'rb'))
pos = {v: (X[i], Y[i]) for i, v in enumerate(V)}
dep = info['tc_depth']; D = max(dep.values())
cm = plt.get_cmap('magma_r')
lev = lambda d: cm(0.06 + 0.88 * (d - 1) / max(1, D - 1))         # level 1 lightest, deepest darkest
tcol = {t: lev(dep[t]) for t in dep}
kept = [g for g in f if r not in g]
import colorsys
mop = 'white' if '--mop-white' in sys.argv else next((a[6:] for a in sys.argv if a.startswith('--mop=')), None)
def comp(c):                                                           # same saturation and brightness, opposite hue
    h, s_, v = colorsys.rgb_to_hsv(*c[:3]); return (*colorsys.hsv_to_rgb((h + 0.5) % 1, s_, v), 1)
fixed = {'white': (1, 1, 1, 1), 'black': (0, 0, 0, 1), 'grey': (0.6, 0.6, 0.6, 1)}
def mopcol(t): return comp(tcol[t]) if mop == 'comp' else fixed[mop]
cols = [mopcol(info['ftc'][frozenset(g)]) if mop and info['fkind'][frozenset(g)] == 'T'
        else tcol[info['ftc'][frozenset(g)]] for g in kept]
print('terminal (MOP) faces:', sum(1 for g in kept if info['fkind'][frozenset(g)] == 'T'), 'of', len(kept))
fig = plt.figure(figsize=(26, 16))
ax = fig.add_axes([0.0, 0.0, 0.62, 1.0]); at = fig.add_axes([0.64, 0.06, 0.35, 0.86])
ax.add_collection(PolyCollection([[pos[v] for v in g] for g in kept], facecolors=cols, edgecolors=cols,
                                 linewidths=0.15))                      # edge in face colour: no seams
be = [(a, b) for a, b in base_edges(info) if a in pos and b in pos]
if '--no-base' not in sys.argv:
    ax.add_collection(LineCollection([[pos[a], pos[b]] for a, b in be], colors='k', linewidths=0.35))
ax.set_xlim(X.min(), X.max()); ax.set_ylim(Y.min(), Y.max()); ax.set_aspect('equal'); ax.axis('off')
_tree_axes(at, info, cm, D, tcol)
at.set_title(f'TC tree: {len(dep)} TCs, {D} levels (same colours)', fontsize=14)
sm = plt.cm.ScalarMappable(cmap=matplotlib.colors.ListedColormap([lev(d) for d in range(1, D + 1)]),
                           norm=matplotlib.colors.BoundaryNorm(np.arange(0.5, D + 1.5), D))
cb = fig.colorbar(sm, ax=at, orientation='horizontal', fraction=0.04, pad=0.02, ticks=range(1, D + 1, 2))
cb.set_label('TC level')
head = next((a[8:] for a in sys.argv if a.startswith('--title=')), f'Random triangulation, {len(V) + 1:,} vertices')
fig.suptitle(f'{head}, root layer left out; faces coloured by TC level'
             + (f"; MOP faces without children {'in the complementary colour' if mop == 'comp' else mop}" if mop else '')
             + ('' if '--no-base' in sys.argv else ', ') + ('' if '--no-base' in sys.argv else 'thin lines = base edges'), fontsize=16, y=0.99)
fig.savefig(out, dpi=150); plt.close(fig)
print('saved', out)
