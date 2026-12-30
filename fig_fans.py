# fig_fans.py  version 1.1  (2026-12-28): black brackets; the shared 0 of the two fan labels stacked above the hatched face
# was: version 1.0: a child TC as p-fans glued at shared 0-faces (lining 3, word 0110101), cut open at the base rung
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
plt.rcParams['font.family'] = 'Liberation Sans'
plt.rcParams['hatch.color'] = '#9a9a9a'
plt.rcParams['hatch.linewidth'] = 1.2
ORANGE, GREY, EDGE = '#d9541e', '#d4d4d4', '#8c8c8c'
PURPLE, GREEN = '#6a5acd', '#1d9e75'

P = {'p0': (0.0, 1.0), 'p1': (2.0, 1.0), 'p2': (4.0, 1.0), 'p0b': (6.0, 1.0)}
C = {'c0': (0.8, 0.0), 'a': (1.9, 0.0), 'b': (3.0, 0.0), 'd': (4.8, 0.0), 'c0b': (6.3, 0.0)}
V = {**P, **C}
faces = [  # (vertices, bit, style)
    (('p0', 'p1', 'c0'), '0', 'white'),
    (('p1', 'c0', 'a'), '1', 'white'),
    (('p1', 'a', 'b'), '1', 'white'),
    (('p1', 'p2', 'b'), '0', 'hatch'),
    (('p2', 'b', 'd'), '1', 'grey'),
    (('p2', 'p0b', 'd'), '0', 'grey'),
    (('p0b', 'd', 'c0b'), '1', 'white'),
]
fig, ax = plt.subplots(figsize=(11, 4.6))
for vs, bit, st in faces:
    pts = [V[v] for v in vs]
    if st == 'hatch':
        ax.add_patch(Polygon(pts, closed=True, facecolor='white', edgecolor=EDGE, lw=1.0, hatch='///', zorder=1))
    else:
        ax.add_patch(Polygon(pts, closed=True, facecolor=GREY if st == 'grey' else 'white', edgecolor=EDGE, lw=1.0, zorder=1))
    cx = sum(p[0] for p in pts) / 3; cy = sum(p[1] for p in pts) / 3
    ax.text(cx, cy, bit, ha='center', va='center', fontsize=17, zorder=5,
            bbox=dict(boxstyle='square,pad=0.12', facecolor='white', edgecolor='none') if st == 'hatch' else None)
ax.plot([0, 6], [1, 1], color='black', lw=4.5, solid_capstyle='round', zorder=3)
ax.plot([0.8, 6.3], [0, 0], color='black', lw=2.6, solid_capstyle='round', zorder=3)
for e in (('p0', 'c0'), ('p0b', 'c0b')):
    (x1, y1), (x2, y2) = V[e[0]], V[e[1]]
    ax.plot([x1, x2], [y1, y2], color=ORANGE, lw=3, zorder=4)
for v in V.values():
    ax.plot(*v, 'o', color='black', ms=7, zorder=6)
for k, s in (('p0', 'p₀'), ('p1', 'p₁'), ('p2', 'p₂'), ('p0b', 'p₀')):
    ax.text(V[k][0], 1.12, s, ha='center', va='bottom', fontsize=17)
for k in ('c0', 'c0b'):
    ax.text(V[k][0], -0.12, 'c₀', ha='center', va='top', fontsize=17)
# brackets over the fans, at different heights so they overlap above the shared 0-face
def bracket(x1, x2, y, up):
    d = -0.1
    ax.plot([x1, x1, x2, x2], [y + d, y, y, y + d], color='black', lw=1.8, solid_joinstyle='miter', zorder=4)
X0, S = 3.0, 0.27           # x of the shared 0 (above the hatched face), spacing of the bits
Y1, Y2 = 1.79, 1.58         # rows of the two labels
bracket(0.0, 4.0, 2.03, True)
bracket(2.0, 6.0, 1.38, False)
for i, b in enumerate('0110'):
    ax.text(X0 - (3 - i) * S, Y1, b, ha='center', va='center', fontsize=16)
ax.text(X0 - 3 * S - 0.25, Y1, '(fan at p₁)', ha='right', va='center', fontsize=15)
for i, b in enumerate('010'):
    ax.text(X0 + i * S, Y2, b, ha='center', va='center', fontsize=16)
ax.text(X0 + 2 * S + 0.25, Y2, '(fan at p₂)', ha='left', va='center', fontsize=15)
from matplotlib.patches import FancyBboxPatch
ax.add_patch(FancyBboxPatch((X0 - 0.12, Y2 - 0.12), 0.24, Y1 - Y2 + 0.24, boxstyle='round,pad=0.02',
                            facecolor='white', edgecolor='#555555', lw=1.0, hatch='///', zorder=3))
for y in (Y1, Y2):
    ax.text(X0, y, '0', ha='center', va='center', fontsize=16, zorder=6,
            bbox=dict(boxstyle='square,pad=0.05', facecolor='white', edgecolor='none'))
ax.set_xlim(-0.4, 6.7); ax.set_ylim(-0.45, 2.12); ax.set_aspect('equal'); ax.axis('off')
fig.savefig('fans.png', dpi=2400 / 11, bbox_inches='tight', pad_inches=0.1, facecolor='white')
