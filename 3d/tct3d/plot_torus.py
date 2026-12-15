# plot_torus.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Plot the smallest 3D counterexample heegaard(3,3,3): 33 vertices, 162 tetrahedra."""
import os
import math, itertools, collections
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from torus3 import heegaard

a = b = m = 3
tets, r, info = heegaard(a, b, m)
base = m * a * b
# BFS depth from the root
adj = collections.defaultdict(set)
for t in tets:
    for u, v in itertools.combinations(t, 2): adj[u].add(v); adj[v].add(u)
dep = {r: 0}; q = collections.deque([r])
while q:
    u = q.popleft()
    for v in adj[u]:
        if v not in dep: dep[v] = dep[u] + 1; q.append(v)

# coordinates: W = standard solid torus, nested tori T1 (outer) .. T3, core c(i) at the tube centre;
# V core d(j) on the z-axis (it closes through infinity)
R = 3.0
def xyz(v):
    if v < base:
        l, rest = divmod(v, a * b); i, j = divmod(rest, b)
        th = 2 * math.pi * i / a; ph = math.pi + 2 * math.pi * (j - 0.5) / b
        rho = 1.5 * (1 - l / m)
        return np.array([(R + rho * math.cos(ph)) * math.cos(th), (R + rho * math.cos(ph)) * math.sin(th), rho * math.sin(ph)])
    if v < base + a:
        th = 2 * math.pi * (v - base) / a
        return np.array([R * math.cos(th), R * math.sin(th), 0.0])
    j = v - base - a
    return np.array([0.0, 0.0, 1.6 * (j - 1)])

cols = {0: '#d62728', 1: '#ff7f0e', 2: '#2ca02c', 3: '#1f77b4', 4: '#9467bd'}
edges = {tuple(sorted(e)) for t in tets for e in itertools.combinations(t, 2)}
level = 3
far = [t for t in tets if min(dep[v] for v in t) >= level]
farset = {tuple(sorted(t)) for t in far}
tri_count = collections.Counter(f for t in far for f in itertools.combinations(sorted(t), 3))
lining = [f for f, c in tri_count.items() if c == 1]
V = {v for f in lining for v in f}; E = {tuple(sorted(e)) for f in lining for e in itertools.combinations(f, 2)}
chi = len(V) - len(E) + len(lining)

fig = plt.figure(figsize=(16, 6.4))
for k, title in enumerate(('Distance layers from the root r', f'Level-{level} lining: a torus (V={len(V)}, E={len(E)}, F={len(lining)}, χ={chi})')):
    ax = fig.add_subplot(1, 3, k + 1, projection='3d')
    ax.set_title(title, fontsize=11)
    if k == 0:
        for u, v in edges:
            if (u >= base + a or v >= base + a) and r not in (u, v): continue   # V's cone edges: only the root's
            p, q2 = xyz(u), xyz(v)
            ax.plot(*zip(p, q2), color='0.75' if r not in (u, v) else '#d62728', lw=0.6 if r not in (u, v) else 0.9, alpha=0.7)
        for v in dep:
            if v >= base + a and v != r: continue
            ax.scatter(*xyz(v), color=cols[dep[v]], s=60 if v != r else 140, edgecolor='k', linewidth=0.4, zorder=5)
        ax.text(*(xyz(r) + np.array([0.35, 0, 0.25])), 'root r', color='#d62728', fontsize=10, zorder=10)
        ax.plot([0, 0], [0, 0], [-2.6, 2.6], ls=':', color='#d62728', lw=1)
        ax.text(0, 0, 2.8, 'core of V (closes through ∞)', fontsize=8, color='#d62728')
        for d in range(5):
            ax.scatter([], [], [], color=cols[d], s=50, edgecolor='k', label=f'depth {d}')
        ax.legend(loc='lower left', fontsize=8)
    else:
        polys = [[xyz(v) for v in f] for f in lining]
        ax.add_collection3d(Poly3DCollection(polys, facecolor='#1f77b4', alpha=0.25, edgecolor='#1f77b4', linewidth=0.8))
        for v in V: ax.scatter(*xyz(v), color=cols[dep[v]], s=60, edgecolor='k', linewidth=0.4)
        core = [base + i for i in range(a)]
        for i in range(a):
            p, q2 = xyz(core[i]), xyz(core[(i + 1) % a]); ax.plot(*zip(p, q2), color=cols[4], lw=2.5)
        for v in core: ax.scatter(*xyz(v), color=cols[4], s=70, edgecolor='k', linewidth=0.4)
        ax.text(R + 0.2, 0, 0.35, 'far region (depth ≥ 3)\n= solid torus around this core', fontsize=8, color=cols[4])
    ax.set_xlim(-4.6, 4.6); ax.set_ylim(-4.6, 4.6); ax.set_zlim(-3, 3)
    ax.view_init(elev=58, azim=-75); ax.set_box_aspect((1, 1, 0.65)); ax.set_axis_off()
ax = fig.add_subplot(1, 3, 3); ax.set_aspect('equal'); ax.set_axis_off()
ax.set_title('Cross-section of W (a meridian disk)', fontsize=11)
for l, (rad, d) in enumerate(((1.5, '1–2'), (1.0, '2'), (0.5, '3'))):
    c = cols[int(d[-1])]
    ax.add_patch(plt.Circle((0, 0), rad, fill=False, color=c, lw=2.5))
    ax.text(rad * 0.72 + 0.05, rad * 0.72 + 0.05, f'T{l+1}: depth {d}', color=c, fontsize=9)
ax.add_patch(plt.Circle((0, 0), 0.5, color=cols[3], alpha=0.12))
ax.scatter([0], [0], s=90, color=cols[4], edgecolor='k', zorder=5)
ax.text(0.08, -0.18, 'core: depth 4', color=cols[4], fontsize=9)
ax.annotate('far region at depth ≥ 3:\nthis disk × circle = solid torus\n(its boundary T3 is the lining)', xy=(0.3, -0.35), xytext=(0.35, -1.75),
            fontsize=8.5, color=cols[3], arrowprops=dict(arrowstyle='->', color=cols[3]))
ax.annotate('outside T1: the coarse solid torus V\ncontaining the root (depth 0)', xy=(-1.45, 0.45), xytext=(-2.4, 1.85),
            fontsize=8.5, color='#d62728', arrowprops=dict(arrowstyle='->', color='#d62728'))
ax.set_xlim(-2.5, 2.5); ax.set_ylim(-2.2, 2.3)
fig.suptitle('Smallest tested 3D counterexample: a 3-sphere made of two solid tori (33 vertices, 162 tetrahedra)', fontsize=12)
fig.text(0.5, 0.02, 'Beyond depth 3 the remaining region is a solid torus, not a ball; its lining is a torus (genus 1), not a sphere. '
         'Shown: the layered solid torus W; the coarse solid torus V holding r is drawn only by its core line.', ha='center', fontsize=8.5)
plt.tight_layout(rect=(0, 0.04, 1, 0.95))
plt.savefig('torus_counterexample.png', dpi=160)
print('lining', len(V), len(E), len(lining), 'chi', chi, 'depths', sorted(collections.Counter(dep.values()).items()))
