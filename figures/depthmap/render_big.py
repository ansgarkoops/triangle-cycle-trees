# render_big.py  version 5  (2026-12-13)
"""Text-free pictures of a big equal-area layout: every face in the colour of
its TC level (magma_r, light yellow for level 1 to near black for the deepest), no edges, no text.
  graph picture: the 16:9 layout filling the frame (v0 bottom-left); outside a non-rectangular outline: white
  tree picture:  the TC tree on its own, same colours (tct_area._tree_axes: node size ~ lining length)
--flip: the colour scale the other way round (magma: near black for level 1, light yellow for the deepest).
--no-4k / --no-tree: skip those pictures.
Usage: python render_big.py graph.pkl layout.pkl out_prefix [--8k] [--flip] [--no-4k] [--no-tree]"""
import sys, pickle, time; sys.path.insert(0, '.')
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from tct_viz import analyse
from tct_area import _tree_axes

t0 = time.time()
g = pickle.load(open(sys.argv[1], 'rb'))
faces, r, v0 = g[3] if len(g) > 3 else g[:3]                        # TCT root (4th item if the layout root differs)
V, F, bnd, anchor, X, Y = pickle.load(open(sys.argv[2], 'rb'))
pre = sys.argv[3]
info = analyse(faces, r, v0)
dep = info['tc_depth']; D = max(dep.values())
cm = plt.get_cmap('magma' if '--flip' in sys.argv else 'magma_r')
lev = lambda d: cm(0.06 + 0.88 * (d - 1) / max(1, D - 1))          # level 1 light, deepest dark
tcol = {t: lev(dep[t]) for t in dep}
X = np.asarray(X, float).copy(); Y = np.asarray(Y, float).copy()
if X[anchor] > X.mean(): X = -X                                     # v0 to the left
if Y[anchor] > Y.mean(): Y = -Y                                     # and to the bottom
cols = [tcol[info['ftc'][frozenset(V[i] for i in f)]] for f in F]
polys = np.stack([np.c_[X[F[:, k]], Y[F[:, k]]] for k in range(3)], axis=1)
print(f'{len(F)} faces, {len(dep)} TCs, {D} levels  ({time.time() - t0:.0f}s)', flush=True)

def graph_png(out, w_px, h_px, dpi):
    fig = plt.figure(figsize=(w_px / dpi, h_px / dpi), dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1])
    lw = 0.4 * 72 / dpi                                             # face-coloured rim of 0.4 pixel: no seams
    ax.add_collection(PolyCollection(polys, facecolors=cols, edgecolors=cols, linewidths=lw))
    ax.set_xlim(X.min(), X.max()); ax.set_ylim(Y.min(), Y.max()); ax.axis('off')
    fig.savefig(out, dpi=dpi); plt.close(fig)
    print('saved', out, f'({time.time() - t0:.0f}s)', flush=True)

if '--no-4k' not in sys.argv: graph_png(f'{pre}_4k.png', 3840, 2160, 300)
if '--8k' in sys.argv: graph_png(f'{pre}_8k.png', 7680, 4320, 600)
if '--no-tree' in sys.argv: sys.exit()
fig = plt.figure(figsize=(3840 / 150, 2160 / 150), dpi=150)     # 150 dpi: moderate dot sizes
at = fig.add_axes([0.01, 0.02, 0.98, 0.96])
_tree_axes(at, info, cm, D, tcol)
fig.savefig(f'{pre}_tree_4k.png', dpi=150); plt.close(fig)
print('saved', f'{pre}_tree_4k.png', f'({time.time() - t0:.0f}s)', flush=True)
