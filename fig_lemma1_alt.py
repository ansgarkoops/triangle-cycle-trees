# fig_lemma1_alt.py  version 1.2  (2026-12-30): writes lemma1_alt.png in the current folder (Figure 6 of arXiv)
# was: fig_lemma1_alt.py  version 1.1  (2026-12-20): Lemma 1 figure: l-gons with l - 3 chords, each with a hint of the TC around it (grey band fading outwards)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path
plt.rcParams['font.family'] = 'Liberation Sans'
fig, axs = plt.subplots(1, 4, figsize=(11, 3.1))
for ax, l in zip(axs, (3, 4, 5, 6)):
    R = 0.5
    V = [(R * np.cos(np.pi / 2 + 2 * np.pi * k / l), R * np.sin(np.pi / 2 + 2 * np.pi * k / l)) for k in range(l)]
    # the TC around the disk: grey, fading with the distance from the boundary (outside only)
    X, Y = np.meshgrid(np.linspace(-0.8, 0.8, 480), np.linspace(-1.0, 0.8, 500))
    P = np.c_[X.ravel(), Y.ravel()]
    inside = Path(V).contains_points(P)
    dmin = np.full(len(P), np.inf)
    for i in range(l):
        A_, B_ = np.array(V[i]), np.array(V[(i + 1) % l])
        AB = B_ - A_; t = np.clip(((P - A_) @ AB) / (AB @ AB), 0, 1)
        dmin = np.minimum(dmin, np.linalg.norm(P - (A_ + t[:, None] * AB), axis=1))
    shade = np.where(inside, 0.0, np.clip(1 - dmin / 0.24, 0, 1) ** 1.6)
    img = np.zeros((500, 480, 4)); img[..., :3] = 0.55; img[..., 3] = (0.42 * shade).reshape(500, 480)
    ax.imshow(img, extent=(-0.8, 0.8, -1.0, 0.8), origin='lower', zorder=0, interpolation='bilinear')
    for k in range(2, l - 1):                       # fan of chords from the top vertex
        ax.plot([V[0][0], V[k][0]], [V[0][1], V[k][1]], color='black', lw=1.3)
    ax.plot([p[0] for p in V] + [V[0][0]], [p[1] for p in V] + [V[0][1]], color='black', lw=3.6, solid_joinstyle='round')
    ax.scatter([p[0] for p in V], [p[1] for p in V], s=40, color='black', zorder=3)
    ax.text(0, -0.72, 'ℓ = %d' % l, ha='center', fontsize=17, fontweight='bold')
    ax.text(0, -0.9, '%d chord%s' % (l - 3, '' if l - 3 == 1 else 's') if l > 3 else 'no chord: one face', ha='center', fontsize=15)
    ax.set_xlim(-0.8, 0.8); ax.set_ylim(-1.0, 0.8); ax.set_aspect('equal'); ax.axis('off')
plt.subplots_adjust(left=0, right=1, top=1, bottom=0, wspace=0.0)
plt.savefig('lemma1_alt.png', dpi=200); print('ok')
