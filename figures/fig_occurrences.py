# fig_occurrences.py  version 1.9  (2026-12-30): writes occurrences.png in the current folder (Figure 5 of arXiv)
# was: fig_occurrences.py  version 1.8  (2026-12-20): the Occurrences figure; vertices lettered in walk order from the leftmost (pinch = c); the TC band is filled smoothly over the notches (fades outward from the convex hull)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle, FancyArrowPatch
import numpy as np

plt.rcParams['font.family'] = 'Liberation Sans'
ORANGE = '#d9541e'
GREY_FACE = '#e6e6e6'
WHEEL = '#c8c8c8'


def node(ax, xy, label, r=0.17, fs=13):
    ax.add_patch(Circle(xy, r, facecolor='white', edgecolor='black', lw=1.3, zorder=6))
    ax.text(xy[0], xy[1] - 0.01, label, ha='center', va='center', fontsize=fs, zorder=7)


def walk_edge(ax, p, q, label_side=1.0):
    p, q = np.array(p), np.array(q)
    d = q - p; L = np.linalg.norm(d); u = d / L
    s, e = p + u * 0.19, q - u * 0.19
    ax.plot([s[0], e[0]], [s[1], e[1]], color='black', lw=2.2, zorder=4, solid_capstyle='round')
    t = (p + q) / 2
    ax.text(t[0], t[1], 'A', ha='center', va='center', fontsize=13, fontweight='bold', zorder=7,
            bbox=dict(boxstyle='round,pad=0.12', fc='white', ec='none'))


def chord(ax, p, q, lab, off):
    ax.plot([p[0], q[0]], [p[1], q[1]], color='black', lw=1.1, zorder=3)
    m = (np.array(p) + np.array(q)) / 2 + np.array(off)
    ax.text(m[0], m[1], lab, ha='center', va='center', fontsize=13, fontweight='bold', zorder=7,
            bbox=dict(boxstyle='round,pad=0.12', fc='white', ec='none'))


def wheel(ax, tri, centre):
    """A tiny pocket: lining triangle tri, one interior vertex, its wheel TC (three faces) faded."""
    for i in range(3):
        a, b = tri[i], tri[(i + 1) % 3]
        ax.add_patch(Polygon([a, b, centre], closed=True, facecolor=WHEEL, edgecolor='#9a9a9a', lw=0.8,
                             alpha=0.55, zorder=1))
    ax.add_patch(Circle(centre, 0.085, facecolor='#9a9a9a', edgecolor='none', alpha=0.8, zorder=2))


def panel(ax, split, title):
    zt = (0, 0.42) if split else (0, 0)     # second occurrence of z (between a and f)
    zb = (0, -0.42) if split else (0, 0)    # first occurrence of z (between d and c)
    a, b, c = (-1.1, 1.0), (-2.2, 0.0), (-1.1, -1.0)
    f, e, d = (1.1, 1.0), (2.2, 0.0), (1.1, -1.0)
    walk = [zb, c, b, a, zt, f, e, d, zb]
    # the TC outside the walk (its parentside is not drawn): every walk edge is the childside edge of one of
    # its 1-faces; the face's two rungs run from the two occurrences towards its parentside vertex, fading out
    # the TC outside the walk: grey, fading outwards. The notches between the two halves are filled: the shade
    # is full inside the convex hull of the walk and fades with the distance from that hull.
    from matplotlib.path import Path
    pts = np.array(walk[:-1], float)
    from scipy.spatial import ConvexHull
    hull = pts[ConvexHull(pts).vertices]
    X, Y = np.meshgrid(np.linspace(-2.85, 2.85, 900), np.linspace(-2.05, 1.75, 600))
    P = np.c_[X.ravel(), Y.ravel()]
    inside = Path(hull).contains_points(P)
    dmin = np.full(len(P), np.inf)
    for i in range(len(hull)):
        A_, B_ = hull[i], hull[(i + 1) % len(hull)]
        AB = B_ - A_; t = np.clip(((P - A_) @ AB) / (AB @ AB), 0, 1)
        dmin = np.minimum(dmin, np.linalg.norm(P - (A_ + t[:, None] * AB), axis=1))
    R = 0.62
    shade = np.where(inside, 1.0, np.clip(1 - dmin / R, 0, 1) ** 1.6)
    img = np.zeros((600, 900, 4)); img[..., :3] = 0.55; img[..., 3] = (0.42 * shade).reshape(600, 900)
    ax.imshow(img, extent=(-2.85, 2.85, -2.05, 1.75), origin='lower', zorder=0, interpolation='bilinear')
    if not split:
        inside_polys = [[zb, c, b, a], [zt, f, e, d]]
    else:
        inside_polys = [[zb, c, b, a, zt, f, e, d]]
    for poly in inside_polys:
        ax.add_patch(Polygon(poly, closed=True, facecolor='white', edgecolor='none', zorder=0.5))
    # Y-chords
    chord(ax, a, c, 'Y', (0.0, 0.0)); chord(ax, f, d, 'Y', (0.0, 0.0))
    # Z
    if split:
        ax.plot([zt[0], zb[0]], [zt[1] - 0.17, zb[1] + 0.17], color=ORANGE, lw=2.2, ls=(0, (4, 2.5)), zorder=3)
        ax.text(0.2, 0.0, 'Z', ha='left', va='center', fontsize=13, fontweight='bold', color=ORANGE, zorder=7)
    # the walk z(bottom) -> c -> b -> a -> z(top) -> f -> e -> d -> z(bottom), pockets on its right
    for p, q in zip(walk, walk[1:]):
        walk_edge(ax, p, q)
    pb, pa = np.array(b), np.array(a)
    u = (pa - pb) / np.linalg.norm(pa - pb); right = np.array([u[1], -u[0]])
    s0 = pb + (pa - pb) * 0.3 + right * 0.2; s1 = pb + (pa - pb) * 0.7 + right * 0.2
    ax.add_patch(FancyArrowPatch(s0, s1, arrowstyle='-|>', mutation_scale=9, color='black', lw=0.8, zorder=5))
    for xy, lab in [(a, 'b'), (b, 'a'), (c, 'g'), (d, 'f'), (e, 'e'), (f, 'd')]:
        node(ax, xy, lab)
    if split:
        node(ax, zt, 'c₁', fs=12); node(ax, zb, 'c₂', fs=12)
    else:
        ax.add_patch(Circle((0, 0), 0.17, facecolor='white', edgecolor=ORANGE, lw=2.4, zorder=6))
        ax.text(0, -0.01, 'c', ha='center', va='center', fontsize=13, zorder=7)
        ax.text(0.3, 0.0, 'Z', ha='left', va='center', fontsize=13, fontweight='bold', color=ORANGE, zorder=7)
    ax.text(0, -1.85, title, ha='center', va='center', fontsize=14)
    ax.set_xlim(-2.85, 2.85); ax.set_ylim(-2.05, 1.75); ax.set_aspect('equal'); ax.axis('off')


fig, axs = plt.subplots(1, 2, figsize=(11, 3.75))
panel(axs[0], False, '(a) the walk passes c twice: a Z-pinch')
panel(axs[1], True, '(b) the two occurrences of c, Z-related')
plt.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01, wspace=0.05)
plt.savefig('occurrences.png', dpi=200)
print('ok')
