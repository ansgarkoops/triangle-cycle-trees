# fig_lemma3.py  version 1.2  (2026-12-20): Lemma 3 figure; (c) impossible: a chord inside a piece; (a) heptagonal disk with three Y-chords, two terminal faces, two pockets; (b) impossible: a second edge between the endpoints of a chord (G is simple); fading hint of the TC
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
from matplotlib.path import Path
import numpy as np

plt.rcParams['font.family'] = 'Liberation Sans'
LIGHT, DARK, EDGE = 'white', '#d4d4d4', '#8c8c8c'
P = [(np.cos(np.radians(90 - k * 360 / 7)), np.sin(np.radians(90 - k * 360 / 7))) for k in range(7)]
P0, P1, P2, P3, P4, P5, P6 = P
XL, XR, YB, YT = -1.35, 1.35, -1.75, 1.35

fig, (ax, bx, cx_) = plt.subplots(1, 3, figsize=(18.6, 7.0))


def band(ax, poly):
    """Fading TC band outside the disk."""
    X, Y = np.meshgrid(np.linspace(XL, XR, 540), np.linspace(YB, YT, 620))
    Q = np.c_[X.ravel(), Y.ravel()]
    inside = Path(poly).contains_points(Q)
    d = np.full(len(Q), np.inf)
    for i in range(len(poly)):
        A, B = np.array(poly[i]), np.array(poly[(i + 1) % len(poly)]); AB = B - A
        t = np.clip(((Q - A) @ AB) / (AB @ AB), 0, 1)
        d = np.minimum(d, np.linalg.norm(Q - (A + t[:, None] * AB), axis=1))
    shade = np.where(inside, 0.0, np.clip(1 - d / 0.3, 0, 1) ** 1.6)
    img = np.zeros((620, 540, 4)); img[..., :3] = 0.55; img[..., 3] = (0.42 * shade).reshape(620, 540)
    ax.imshow(img, extent=(XL, XR, YB, YT), origin='lower', zorder=0, interpolation='bilinear')


band(ax, P)

# terminal faces (white)
for f in [(P1, P2, P3), (P4, P5, P6)]:
    ax.add_patch(Polygon(f, closed=True, facecolor=LIGHT, edgecolor=EDGE, lw=1.0, zorder=1))
# triangular pocket P0 P1 P3 with one interior vertex
u = tuple(np.mean([P0, P1, P3], axis=0) + np.array([0.03, 0.02]))
for f in [(P0, P1, u), (P1, P3, u), (P3, P0, u)]:
    ax.add_patch(Polygon(f, closed=True, facecolor=DARK, edgecolor=EDGE, lw=1.0, zorder=1))
# 4-sided pocket P0 P3 P4 P6 with three interior vertices, chordless
a, b, c = (-0.12, 0.32), (0.02, -0.52), (-0.33, -0.22)
for f in [(P0, P3, a), (P3, b, a), (P3, P4, b), (P4, c, b), (P4, P6, c), (P6, a, c), (P6, P0, a), (a, b, c)]:
    ax.add_patch(Polygon(f, closed=True, facecolor=DARK, edgecolor=EDGE, lw=1.0, zorder=1))

chords = [(P1, P3), (P0, P3), (P4, P6)]
for p, q in chords:
    ax.plot([p[0], q[0]], [p[1], q[1]], color='black', lw=2.0, zorder=2)
ax.plot([p[0] for p in P] + [P0[0]], [p[1] for p in P] + [P0[1]], color='black', lw=4.5,
        solid_joinstyle='round', zorder=3)
ax.scatter([p[0] for p in P], [p[1] for p in P], s=70, color='black', zorder=4)
for w in [u, a, b, c]:
    ax.add_patch(Circle(w, 0.055, facecolor='white', edgecolor='black', lw=2.0, zorder=5))
# Y labels on the chords, in white boxes
for (p, q), s in zip(chords, [0.5, 0.62, 0.72]):
    m = (p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1]))
    ax.text(*m, 'Y', ha='center', va='center', fontsize=17, zorder=6,
            bbox=dict(boxstyle='square,pad=0.15', facecolor='white', edgecolor='none'))

ax.text(0, -1.33, '(a) A disk Δ and its chords', ha='center', fontsize=22, fontweight='bold')
ax.text(0, -1.55, 'two terminal faces, two pockets', ha='center', fontsize=17)
ax.set_xlim(XL, XR); ax.set_ylim(YB, YT); ax.set_aspect('equal'); ax.axis('off')

# (b) after the first cut along the chord uv: a second edge between u and v is impossible
H = [(np.cos(np.radians(90 - k * 60)), np.sin(np.radians(90 - k * 60))) for k in range(6)]
u, v = H[0], H[3]
band(bx, H)
bx.add_patch(Polygon([H[3], H[4], H[5], H[0]], closed=True, facecolor=DARK, edgecolor='none', zorder=1))
bx.add_patch(Polygon([H[0], H[1], H[2], H[3]], closed=True, facecolor=LIGHT, edgecolor='none', zorder=1))
bx.plot([u[0], v[0]], [u[1], v[1]], color='black', lw=2.0, zorder=2)
t = np.linspace(0, 1, 100)
cx, cy = -0.55 * np.sin(np.pi * t), 1 - 2 * t
bx.plot(cx, cy, color='black', lw=2.0, ls=(0, (4, 3)), zorder=2)
bx.plot([p[0] for p in H] + [u[0]], [p[1] for p in H] + [u[1]], color='black', lw=4.5,
        solid_joinstyle='round', zorder=3)
bx.scatter([p[0] for p in H], [p[1] for p in H], s=70, color='black', zorder=4)
bx.text(0, 0.0, 'Y', ha='center', va='center', fontsize=17, zorder=6,
        bbox=dict(boxstyle='square,pad=0.15', facecolor='white', edgecolor='none'))
bx.text(-0.55, 0.0, '?', ha='center', va='center', fontsize=20, fontweight='bold', zorder=6,
        bbox=dict(boxstyle='square,pad=0.15', facecolor=DARK, edgecolor='none'))
bx.text(0.1, 1.06, 'u', ha='left', va='center', fontsize=19, style='italic')
bx.text(0.1, -1.06, 'v', ha='left', va='center', fontsize=19, style='italic')
bx.text(-0.68, 0.38, 'Δ₁', ha='center', va='center', fontsize=19)
bx.text(0.45, 0.0, 'Δ₂', ha='center', va='center', fontsize=19)
bx.text(0, -1.33, '(b) Impossible: a second edge uv', ha='center', fontsize=22, fontweight='bold')
bx.text(0, -1.55, 'G is simple: no other edge joins u and v', ha='center', fontsize=17)
bx.set_xlim(XL, XR); bx.set_ylim(YB, YT); bx.set_aspect('equal'); bx.axis('off')

# (c) a piece has no chord: an edge xy inside the piece would be a chord of ∂Δ, already cut
c_ = cx_
band(c_, H)
c_.add_patch(Polygon([H[3], H[4], H[5], H[0]], closed=True, facecolor=DARK, edgecolor='none', zorder=1))
c_.add_patch(Polygon([H[0], H[1], H[2], H[3]], closed=True, facecolor=LIGHT, edgecolor='none', zorder=1))
c_.plot([u[0], v[0]], [u[1], v[1]], color='black', lw=2.0, zorder=2)
x_, y_ = H[5], H[3]
c_.plot([x_[0], y_[0]], [x_[1], y_[1]], color='black', lw=2.0, ls=(0, (4, 3)), zorder=2)
c_.plot([p[0] for p in H] + [u[0]], [p[1] for p in H] + [u[1]], color='black', lw=4.5,
        solid_joinstyle='round', zorder=3)
c_.scatter([p[0] for p in H], [p[1] for p in H], s=70, color='black', zorder=4)
c_.text(0, 0.0, 'Y', ha='center', va='center', fontsize=17, zorder=6,
        bbox=dict(boxstyle='square,pad=0.15', facecolor='white', edgecolor='none'))
m = ((x_[0] + y_[0]) / 2, (x_[1] + y_[1]) / 2)
c_.text(*m, '?', ha='center', va='center', fontsize=20, fontweight='bold', zorder=6,
        bbox=dict(boxstyle='square,pad=0.15', facecolor=DARK, edgecolor='none'))
c_.text(0.1, 1.06, 'u', ha='left', va='center', fontsize=19, style='italic')
c_.text(0.1, -1.06, 'v', ha='left', va='center', fontsize=19, style='italic')
c_.text(x_[0] - 0.1, x_[1] + 0.06, 'x', ha='right', va='bottom', fontsize=19, style='italic')
c_.text(-0.33, 0.5, 'Δ₁', ha='center', va='center', fontsize=19)
c_.text(0.45, 0.0, 'Δ₂', ha='center', va='center', fontsize=19)
c_.text(0, -1.33, '(c) Impossible: a chord xv of Δ₁', ha='center', fontsize=22, fontweight='bold')
c_.text(0, -1.55, 'it would be a chord of ∂Δ, cut already', ha='center', fontsize=17)
c_.set_xlim(XL, XR); c_.set_ylim(YB, YT); c_.set_aspect('equal'); c_.axis('off')
fig.savefig('lemma3.png', dpi=3300 / 18.6, bbox_inches='tight', pad_inches=0.15, facecolor='white')
