# extremes.py  version 1.8  (2026-12-14: workspace paths replaced by paths relative to the script; drawing unchanged)
"""The three extreme TC trees at n = 15 -- flat, deep, bushy -- drawn with the root layer left out (the outer
polygon is the link of r) above their TC trees. Writes extremes_n15.png and bushy_n15.png."""
import sys, math
from collections import defaultdict
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
import os; _here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _here); sys.path.insert(0, os.path.join(_here, '../experiments/uniform'))
from tct_viz import analyse
from ps_sampler import check

R = 0


def build(pos, tris, ring):
    """pos: vertex -> (x, y) for every vertex but the root; tris: triangles inside the ring; ring: link of r, CCW."""
    faces = []
    for t in tris:
        a, b, c = t
        (x1, y1), (x2, y2), (x3, y3) = pos[a], pos[b], pos[c]
        faces.append((a, b, c) if (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1) > 0 else (a, c, b))
    k = len(ring)
    for i in range(k):
        faces.append((ring[(i + 1) % k], ring[i], R))
    check(faces, len(pos) + 1)
    return faces


def polygon(vs, rad=1.0, rot=math.pi / 2):
    k = len(vs)
    return {v: (rad * math.cos(rot + 2 * math.pi * i / k), rad * math.sin(rot + 2 * math.pi * i / k)) for i, v in enumerate(vs)}


def centroid(pos, t):
    return (sum(pos[v][0] for v in t) / 3, sum(pos[v][1] for v in t) / 3)


# flat: r + a MOP on the 14-gon (a zigzag triangulation, so it is not just a fan)
ring = list(range(1, 15)); pos = polygon(ring)
lo, hi, tris = 0, 13, []
order = []
while hi - lo > 1:
    if len(order) % 2 == 0: tris.append((ring[lo], ring[lo + 1], ring[hi])); lo += 1
    else: tris.append((ring[lo], ring[hi - 1], ring[hi])); hi -= 1
    order.append(1)
flat = (build(pos, tris, ring), pos, ring)

# deep: nested triangles 1-2-3, 4-5-6, 7-8-9, 10-11-12 with antiprism rings, then 13, 14 inside
pos = {}; tris = []
layers = [[1, 2, 3], [4, 5, 6], [7, 8, 9], [10, 11, 12]]
RADII = [1.0, 0.36, 0.13, 0.047]        # ratio 0.36 per ring, so no ring has sliver faces
for j, L in enumerate(layers):
    pos.update(polygon(L, rad=RADII[j], rot=math.pi / 2 + j * math.pi / 3))
for A, B in zip(layers, layers[1:]):
    for i in range(3):
        tris.append((A[i], A[(i + 1) % 3], B[i])); tris.append((A[(i + 1) % 3], B[(i + 1) % 3], B[i]))
a, b, c = layers[-1]
pos[13] = centroid(pos, (a, b, c)); pos[14] = centroid(pos, (a, b, 13))
tris += [(b, c, 13), (c, a, 13), (a, b, 14), (b, 13, 14), (13, a, 14)]
pos = {v: (x * 4 / 3, (y + 0.5) * 4 / 3 - 1) for v, (x, y) in pos.items()}   # stretch to the full height of the other panels
deep = (build(pos, tris, layers[0]), pos, layers[0])

# bushy: r + a MOP on the octagon + one vertex stacked in each of its 6 triangles
ring = list(range(1, 9)); pos = polygon(ring)
mop = [(1, 2, 3), (3, 4, 5), (5, 6, 7), (7, 8, 1), (1, 3, 5), (1, 5, 7)]
tris = []
for i, t in enumerate(mop):
    v = 9 + i; pos[v] = centroid(pos, t)
    a, b, c = t; tris += [(a, b, v), (b, c, v), (c, a, v)]
bushy = (build(pos, tris, ring), pos, ring)

cmap = plt.get_cmap('magma_r')


def paint(ax, f, pos, ring, info, col, lim=1.1, cx=0.0, cy=0.0):
    polys = [[pos[v] for v in t] for t in f if R not in t]
    cs = [col(info['fdepth'][frozenset(t)]) for t in f if R not in t]
    ax.add_collection(PolyCollection(polys, facecolors=cs, edgecolors='#9a9a9a', linewidths=0.5, clip_on=False))
    segs = []
    for t in f:
        key = frozenset(t)
        if R in t or info['fkind'][key] != '1': continue
        T = info['ftc'][key]; ws = [v for v in t if info['vtc'].get(v) == T]
        if len(ws) == 2: segs.append([pos[ws[0]], pos[ws[1]]])
    k = len(ring)
    segs += [[pos[ring[i]], pos[ring[(i + 1) % k]]] for i in range(k)]          # childside walk of T0
    walk = {frozenset((tuple(a), tuple(b))) for a, b in segs}
    ychords = []
    for t in f:
        if R in t: continue
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            if a < b and info['vtc'].get(a) == info['vtc'].get(b) and frozenset((tuple(pos[a]), tuple(pos[b]))) not in walk:
                ychords.append([pos[a], pos[b]])
    L = lambda sg: math.dist(sg[0], sg[1])
    thin = lambda w, sg: w * min(1.0, L(sg) / 0.25)        # short edges (the small inner triangles) get thinner lines
    ax.add_collection(LineCollection(ychords, colors='#111111', linewidths=[thin(1.3, sg) for sg in ychords], clip_on=False))
    ax.add_collection(LineCollection(segs, colors='#111111', linewidths=[thin(2.4, sg) for sg in segs], clip_on=False))
    near = {v: min(math.dist(pos[v], pos[u]) for t in f if v in t and R not in t for u in t if u != v) for v in pos}
    ax.scatter([pos[v][0] for v in pos], [pos[v][1] for v in pos], s=[14 * min(1.0, near[v] / 0.25) ** 2 for v in pos], c='#111111', zorder=3, clip_on=False)
    ax.set_xlim(cx - lim, cx + lim); ax.set_ylim(cy - lim, cy + lim); ax.set_aspect('equal'); ax.axis('off')


def draw(ax, at, G, title, maxd_all, zoom=None):
    f, pos, ring = G
    info = analyse(f, R, ring[0])
    col = lambda d: '#ffffff' if d >= maxd_all else cmap(0.12 + 0.8 * (d - 1) / max(1, maxd_all - 1))   # deepest level unshaded
    paint(ax, f, pos, ring, info, col)
    if zoom:
        cx, cy, lim = zoom
        ins = ax.inset_axes([0.64, -0.13, 0.37, 0.37])
        paint(ins, f, pos, ring, info, col, lim, cx, cy)
        ins.add_patch(plt.Rectangle((cx - lim, cy - lim), 2 * lim, 2 * lim, fill=False, ec='#666666', lw=0.8))
        ax.add_patch(plt.Rectangle((cx - lim, cy - lim), 2 * lim, 2 * lim, fill=False, ec='#666666', lw=0.8))
    ax.set_title(title, loc='left', fontsize=12)
    par, dep, kids, addr = info['tc_parent'], info['tc_depth'], info['tc_children'], info['tc_address']
    x = {}; cnt = [0]
    def place(t):
        ch = kids.get(t, [])
        if not ch: x[t] = cnt[0]; cnt[0] += 1
        else:
            for c in ch: place(c)
            x[t] = sum(x[c] for c in ch) / len(ch)
    place(0)
    for t in x:
        if par[t] is not None: at.plot([x[par[t]], x[t]], [-dep[par[t]], -dep[t]], color='#555555', lw=1)
    for t in x:
        at.scatter([x[t]], [-dep[t]], s=80 + 20 * info['tc_lining'][t], color=col(dep[t]), edgecolors='#111111', linewidths=0.8, zorder=3)
        at.text(x[t] + 0.15, -dep[t] + 0.22, 'T₀' if t == 0 else addr[t], fontsize=8.5, color='#222222')
    at.set_ylim(-maxd_all - 0.6, -0.4); at.set_xlim(min(x.values()) - 0.7, max(x.values()) + 1.0)
    at.set_yticks([-d for d in range(1, maxd_all + 1)]); at.set_yticklabels([f'level {d}' for d in range(1, maxd_all + 1)], fontsize=8.5)
    at.set_xticks([])
    for s in ('top', 'right', 'bottom'): at.spines[s].set_visible(False)
    at.spines['left'].set_color('#999999')
    deg = len(ring)
    at.set_title(f'{len(x)} TC{"s" if len(x) > 1 else ""}, height {max(dep.values())}, root degree {deg}', loc='left', fontsize=10.5, color='#333333')
    return info


fig = plt.figure(figsize=(15, 9.5))
cols = [(flat, 'Flat'), (deep, 'Deep'), (bushy, 'Bushy')]
for j, (G, name) in enumerate(cols):
    ax = fig.add_axes([0.02 + j * 0.33, 0.42, 0.29, 0.5]); at = fig.add_axes([0.05 + j * 0.33, 0.05, 0.26, 0.3])
    draw(ax, at, G, f'{name}, n = 15', 5)
fig.suptitle('The three extreme TC trees for n = 15 (root layer left out: r is joined to every vertex of the outer polygon).\nThick lines: childside walks; thin black lines: Y-chords.', x=0.01, ha='left', fontsize=13)
fig.savefig('extremes_n15.png', dpi=200)

fig = plt.figure(figsize=(12, 6))
ax = fig.add_axes([0.02, 0.05, 0.45, 0.82]); at = fig.add_axes([0.55, 0.25, 0.42, 0.5])
info = draw(ax, at, bushy, 'Bushy, n = 15: r + a MOP on its octagonal link + one vertex in each triangle', 5)
at.set_ylim(-2.6, -0.4)
fig.savefig('bushy_n15.png', dpi=200)
print('bushy TCs', len(info['tc_depth']), {info['tc_address'][t] or 'T0': info['tc_lining'][t] for t in info['tc_depth']})
