# fig_lemma2.py  version 1.2  (2026-12-30): writes lemma2.png in the current folder (Figure 7 of arXiv)
# was: fig_lemma2.py  version 1.1  (2026-12-20): Lemma 2 figure; faces white, the fan light grey, a fading hint of the TC around the pocket
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
import numpy as np
from matplotlib.path import Path

plt.rcParams['font.family'] = 'Liberation Sans'
LIGHT, DARK, EDGE = 'white', '#d4d4d4', '#8c8c8c'
top, ur, lr, bot, ll, ul = (0, 1), (0.866, 0.5), (0.866, -0.5), (0, -1), (-0.866, -0.5), (-0.866, 0.5)
hexv = [top, ur, lr, bot, ll, ul]


def labels(ax):
    ax.text(0, 1.13, r'$b_{i-1}$', ha='center', va='bottom', fontsize=19)
    ax.text(0.96, 0.53, r'$b_i$', ha='left', va='center', fontsize=19)
    ax.text(0.96, -0.55, r'$b_{i+1}$', ha='left', va='center', fontsize=19)


def band(ax):
    """The TC around the pocket: grey, fading with the distance outside the hexagon."""
    X, Y = np.meshgrid(np.linspace(-1.25, 1.45, 540), np.linspace(-1.75, 1.35, 620))
    P = np.c_[X.ravel(), Y.ravel()]
    inside = Path(hexv).contains_points(P)
    dmin = np.full(len(P), np.inf)
    for i in range(6):
        A_, B_ = np.array(hexv[i]), np.array(hexv[(i + 1) % 6])
        AB = B_ - A_; t = np.clip(((P - A_) @ AB) / (AB @ AB), 0, 1)
        dmin = np.minimum(dmin, np.linalg.norm(P - (A_ + t[:, None] * AB), axis=1))
    shade = np.where(inside, 0.0, np.clip(1 - dmin / 0.3, 0, 1) ** 1.6)
    img = np.zeros((620, 540, 4)); img[..., :3] = 0.55; img[..., 3] = (0.42 * shade).reshape(620, 540)
    ax.imshow(img, extent=(-1.25, 1.45, -1.75, 1.35), origin='lower', zorder=0, interpolation='bilinear')


def draw(ax, faces, dark, interior, extra=()):
    band(ax)
    for f in faces:
        ax.add_patch(Polygon(f, closed=True, facecolor=DARK if f in dark else LIGHT, edgecolor=EDGE, lw=1.0, zorder=1))
    for p, q in extra:
        ax.plot([p[0], q[0]], [p[1], q[1]], color='black', lw=2.0, zorder=2)
    ax.plot([p[0] for p in hexv] + [top[0]], [p[1] for p in hexv] + [top[1]], color='black', lw=4.5,
            solid_joinstyle='round', zorder=3)
    ax.scatter([p[0] for p in hexv], [p[1] for p in hexv], s=70, color='black', zorder=4)
    for w in interior:
        ax.add_patch(Circle(w, 0.06, facecolor='white', edgecolor='black', lw=2.0, zorder=5))
    labels(ax)
    ax.set_xlim(-1.25, 1.45); ax.set_ylim(-1.75, 1.35); ax.set_aspect('equal'); ax.axis('off')


fig, axs = plt.subplots(1, 2, figsize=(11, 6.2))
# (a) the p-fan at b_i: three faces, inner vertices w1, w3 in W
w1, w2, w3 = (0.23, 0.36), (-0.49, 0.0), (0.24, -0.37)
fa = [(ul, top, w1), (top, ur, w1), (ur, w1, w3), (ur, lr, w3), (lr, bot, w3), (bot, w3, w2), (bot, ll, w2),
      (ll, ul, w2), (ul, w1, w2), (w1, w2, w3)]
draw(axs[0], fa, [(top, ur, w1), (ur, w1, w3), (ur, lr, w3)], [w1, w2, w3])
axs[0].text(0.1, -1.33, '(a) The p-fan at $\\mathbf{b_i}$', ha='center', fontsize=22, fontweight='bold')
axs[0].text(0.1, -1.55, 'at least two faces; inner vertices in W', ha='center', fontsize=17)
# (b) impossible: a fan of one face at b_i, whose third edge would be a chord
c = (0, -0.12)
fb = [(top, ur, lr), (top, lr, c), (lr, bot, c), (bot, ll, c), (ll, ul, c), (ul, top, c)]
draw(axs[1], fb, [(top, ur, lr)], [c], extra=[(top, lr)])
axs[1].text(0.1, -1.33, '(b) Impossible: a fan of one face', ha='center', fontsize=22, fontweight='bold')
axs[1].text(0.1, -1.55, '$b_{i-1}b_{i+1}$ would be a chord: ruled out', ha='center', fontsize=17)
plt.subplots_adjust(left=0, right=1, top=1, bottom=0, wspace=0.02)
plt.savefig('lemma2.png', dpi=200)
print('ok')
