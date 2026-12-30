# fig_lemma4i.py  version 1.5  (2026-12-29): the sets of Lemma 4 (W, U, W \ U, F', C(T'), K), part (i) of its proof, and part (iii) in panels (c), (d)
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scipy.spatial import Delaunay
plt.rcParams['mathtext.fontset'] = 'cm'

# pocket lining dP: hexagon b0..b5; U: pentagon u0..u4; W \ U: two vertices
B = [np.array([3.0 * np.cos(t), 3.0 * np.sin(t)]) for t in np.radians(90 + 60 * np.arange(6))]
U = [np.array([1.65 * np.cos(t), 1.65 * np.sin(t)]) for t in np.radians(70 + 72 * np.arange(5))]
X = [np.array([-0.45, -0.15]), np.array([0.5, 0.2])]

def ang(p): return np.arctan2(p[1], p[0]) % (2 * np.pi)

# F': the ring between the hexagon and the pentagon (merge by angle)
F1 = []
bi = sorted(range(6), key=lambda i: ang(B[i])); ui = sorted(range(5), key=lambda i: ang(U[i]))
seq = sorted([('b', i, ang(B[i])) for i in range(6)] + [('u', i, ang(U[i])) for i in range(5)], key=lambda t: t[2])
P = {('b', i): B[i] for i in range(6)}; P.update({('u', i): U[i] for i in range(5)}); P.update({('x', i): X[i] for i in range(2)})
# walk once around: at each event, the new vertex makes a face with the last b and last u seen
lastb = ('b', bi[-1]); lastu = ('u', ui[-1])
for kind, i, _ in seq:
    v = (kind, i)
    F1.append((lastb, lastu, v))
    if kind == 'b': lastb = v
    else: lastu = v
# K: Delaunay of pentagon + interior
inner = [('u', i) for i in range(5)] + [('x', 0), ('x', 1)]
tri = Delaunay(np.array([P[v] for v in inner]))
K = [tuple(inner[j] for j in s) for s in tri.simplices]

def face(ax, f, fc, ec='0.45', lw=0.6, hatch=None, z=1):
    ax.add_patch(Polygon([P[v] for v in f], closed=True, fc=fc, ec=ec, lw=lw, hatch=hatch, zorder=z))

def base(ax):
    for f in F1: face(ax, f, '0.62')
    for f in K: face(ax, f, '0.88')
    hb = np.array(B + [B[0]]); ax.plot(hb[:, 0], hb[:, 1], 'k', lw=3, zorder=3)
    hu = np.array([U[i] for i in ui] + [U[ui[0]]]); ax.plot(hu[:, 0], hu[:, 1], 'k', lw=2.2, zorder=3)
    for b in B: ax.plot(*b, 's', ms=8, mfc='k', mec='k', zorder=5)
    for u in U: ax.plot(*u, 'o', ms=9, mfc='k', mec='k', zorder=5)
    for x in X: ax.plot(*x, 'o', ms=9, mfc='w', mec='k', mew=1.4, zorder=5)
    ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-4.6, 4.6); ax.set_ylim(-3.7, 3.9)

fig, AX = plt.subplots(2, 2, figsize=(13, 11.6))
axs = AX.ravel()
ax = axs[0]; base(ax)
ax.set_title('(a)  the sets', fontsize=19, loc='left')
kw = dict(fontsize=17, zorder=8)
ax.annotate(r'$\partial\mathcal{P}$ (lining, squares)', B[1], xytext=(-4.6, 3.45), arrowprops=dict(arrowstyle='-', lw=0.8), **kw)
ax.annotate(r"$F'$ (dark grey): the faces of $T'$", (P[('b', 4)] * 0.55 + P[('b', 3)] * 0.45) * 0.86,
            xytext=(0.3, -3.65), arrowprops=dict(arrowstyle='-', lw=0.8), **kw)
ax.annotate(r"$U=I(T')$: black dots on $C(T')$", U[0], xytext=(1.2, 3.45), arrowprops=dict(arrowstyle='-', lw=0.8), **kw)
ax.text(-0.75, 0.55, r'$\mathcal{K}$', fontsize=24, zorder=8)
ax.annotate(r"$W\setminus U$ (white)", X[0], xytext=(-4.6, -3.65), arrowprops=dict(arrowstyle='-', lw=0.8), **kw)

ax = axs[1]; base(ax)
ax.set_title('(b)  part (i) of the proof', fontsize=19, loc='left')
# a face with a vertex on dP lies in F' (a 0-face: two lining vertices)
f0 = [f for f in F1 if sum(v[0] == 'b' for v in f) == 2][1]
face(ax, f0, '0.62', ec='k', lw=2.4, z=4)
c0 = np.mean([P[v] for v in f0], axis=0)
ax.annotate("touches $\\partial\\mathcal{P}$,\nso in $F'$", c0, xytext=(2.4, 2.9), arrowprops=dict(arrowstyle='->', lw=1), **kw)
# a vertex of W \ U: all its faces in K
x = ('x', 1)
for f in K:
    if x in f: face(ax, f, '0.88', ec='0.45', lw=0.6, hatch='///', z=2)
ax.annotate('no neighbour on $\\partial\\mathcal{P}$:\nall its faces in $\\mathcal{K}$', X[1], xytext=(1.0, -3.65),
            arrowprops=dict(arrowstyle='->', lw=1), **kw)
# u in U with a neighbour b on the lining: both faces on ub lie in F'
u = ('u', 2)
cand = [f for f in F1 if u in f]
bs = sorted({v for f in cand for v in f if v[0] == 'b'}, key=lambda v: np.linalg.norm(P[v] - P[u]))
b = bs[0]
for f in F1:
    if u in f and b in f: face(ax, f, '0.62', ec='0.45', lw=0.6, hatch='\\\\', z=2)
ax.plot(*zip(P[u], P[b]), color='k', lw=3.5, zorder=6)
ax.text(*(P[u] + np.array([0.18, 0.12])), '$u$', fontsize=20, zorder=9)
ax.text(*(P[b] + np.array([-0.45, -0.1])), '$b$', fontsize=20, zorder=9)
ax.annotate("faces on $ub$ in $F'$,\nso $u$ is not inside $\\mathcal{K}$",
            (P[u] + P[b]) / 2, xytext=(-4.6, -3.65), arrowprops=dict(arrowstyle='->', lw=1), **kw)

# ---- (c), (d): part (iii), schematic
from matplotlib.patches import Rectangle
H = np.array(B + [B[0]])
def blob(c, rx, ry, n=40, rot=0.0):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.c_[c[0] + rx * np.cos(t + rot), c[1] + ry * np.sin(t + rot)]
def frame(ax):
    ax.add_patch(Rectangle((-4.6, -3.7), 9.2, 7.6, fc='w', ec='0.7', lw=0, hatch='.', zorder=0))
    ax.add_patch(Polygon(B, closed=True, fc='0.62', ec='none', zorder=1))
    ax.plot(H[:, 0], H[:, 1], 'k', lw=3, zorder=3)
    for b in B: ax.plot(*b, 's', ms=8, mfc='k', mec='k', zorder=5)
    ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-4.6, 4.6); ax.set_ylim(-3.7, 3.9)

ax = axs[2]; frame(ax)
ax.set_title(r'(c)  $\mathcal{Q}^c$ is connected', fontsize=19, loc='left')
z = np.array([0.0, -0.1])
Q1 = np.vstack([z, [-0.7, 0.9], [-1.6, 1.05], [-2.0, 0.2], [-1.5, -0.8], [-0.6, -0.75]])
Q2 = np.vstack([z, [0.6, -0.85], [1.6, -0.9], [2.05, 0.1], [1.5, 1.0], [0.6, 0.8]])
ax.add_patch(Polygon(Q2, closed=True, fc='0.88', ec='k', lw=2.2, zorder=2))
ax.add_patch(Polygon(Q1, closed=True, fc='w', ec='k', lw=2.2, zorder=2))
# hatch everything except Q1: overlay on ring and Q2 (outside already dotted)
ax.add_patch(Polygon(B, closed=True, fc='none', ec='none', hatch='\\\\', zorder=1.5))
ax.add_patch(Polygon(Q2, closed=True, fc='none', ec='none', hatch='\\\\', zorder=2.5))
ax.plot(*z, 'o', ms=9, mfc='k', mec='k', zorder=6)
ax.text(-1.35, 0.05, r'$\mathcal{Q}$', fontsize=26, zorder=8)
ax.text(1.0, 0.0, r"$\mathcal{Q}_2$", fontsize=22, zorder=8, bbox=dict(fc='0.88', ec='none', pad=1))
ax.text(z[0] - 0.1, z[1] - 0.6, '$z$', fontsize=20, zorder=8)
ax.text(-4.5, 3.5, r'outside $\mathcal{P}$ (dotted)', fontsize=17, zorder=8, bbox=dict(fc='w', ec='none', pad=1))
ax.annotate(r"$F'$: a ring on $\partial\mathcal{P}$", (0.3, 2.1), xytext=(0.6, 3.5),
            arrowprops=dict(arrowstyle='-', lw=0.8), fontsize=17, zorder=8, bbox=dict(fc='w', ec='none', pad=1))
ax.text(-4.5, -3.6, r'everything but $\mathcal{Q}$ hangs together', fontsize=17, zorder=8, bbox=dict(fc='w', ec='none', pad=1))

ax = axs[3]; frame(ax)
ax.set_title(r'(d)  no pinch inside one $\mathcal{Q}$', fontsize=19, loc='left')
zp = np.array([0.0, -1.5])
outer = np.vstack([zp, [1.1, -1.25], [1.9, -0.2], [1.6, 1.0], [0.4, 1.6], [-0.9, 1.4], [-1.85, 0.4], [-1.6, -0.9], [-0.9, -1.4]])
hole = np.array([zp, [0.35, -0.25], [-0.35, -0.25]])
ax.add_patch(Polygon(outer, closed=True, fc='0.88', ec='k', lw=2.2, zorder=2))
ax.add_patch(Polygon(hole, closed=True, fc='0.62', ec='k', lw=2.2, zorder=3))
tt = np.linspace(0, 1, 40)[:, None]
th = np.radians(np.linspace(-50, 230, 160))
ell = np.c_[1.05 * np.cos(th), 0.15 + 0.95 * np.sin(th)]
gam = np.vstack([zp + (ell[0] - zp) * tt, ell, ell[-1] + (zp - ell[-1]) * tt])
ax.plot(gam[:, 0], gam[:, 1], 'k--', lw=1.8, zorder=4)
ax.plot(*zp, 'o', ms=9, mfc='k', mec='k', zorder=6)
ax.text(zp[0] + 0.15, zp[1] - 0.55, '$z$', fontsize=20, zorder=8)
ax.text(-1.6, -0.45, r'$\mathcal{Q}$', fontsize=24, zorder=8)
ax.text(0.15, 0.45, r'$\gamma$', fontsize=22, zorder=8)
ax.annotate("a face of $F'$ at $z$,\ncut off from $\\partial\\mathcal{P}$ by $\\gamma$", (0.0, -0.75), xytext=(0.3, -3.6),
            arrowprops=dict(arrowstyle='->', lw=1), fontsize=17, zorder=8, bbox=dict(fc='w', ec='none', pad=1))

plt.tight_layout()
plt.savefig('fig_lemma4i.png', dpi=150, bbox_inches='tight', pad_inches=0.1)
print(len(F1), len(K))
