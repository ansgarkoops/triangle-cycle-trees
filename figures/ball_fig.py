# ball_fig.py  version 1.0  (2026-12-13): every prefix of the TCT code is a ball; the valence coder and Edgebreaker after the same number of faces hold something else
"""Three rows of three panels on one Delaunay-like triangulation (convex hull of random points on the sphere,
drawn by stereographic projection from the antipode of the root r). Top: the faces the TCT decoder holds
after the prefix that contains the ball of radius k; this is exactly the ball (asserted). Below: the faces the
valence coder (adaptive conquest) and Edgebreaker (CLERS order, started on the root face) hold after the same
number of faces. The ball is outlined; faces are shaded by the distance from r of their nearest vertex;
ball faces not yet decoded are hatched.  python3 ball_fig.py"""
import os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../tct')); sys.path.insert(0, os.path.join(HERE, '../experiments/ball_prefix'))
import numpy as np
from scipy.spatial import ConvexHull
from lazy2 import tct_run
from model2 import Model
from ball_prefix import eb_order, dist
from valence_baseline import valence_run, Recorder as VRec

N, SEED, KS = 900, 7, (2, 4, 6)
rng = np.random.default_rng(SEED)
P = rng.normal(size=(N, 3)); P /= np.linalg.norm(P, axis=1)[:, None]
H = ConvexHull(P); f = []
for (a, b, c), eq in zip(H.simplices, H.equations):
    if np.dot(np.cross(P[b] - P[a], P[c] - P[a]), eq[:3]) < 0: b, c = c, b
    f.append((int(a), int(b), int(c)))
r = int(np.argmax(P[:, 2]))                                    # the root: the north pole, projected to the centre
w = next(x for x in f if r in x); i = w.index(r); v0 = w[(i + 1) % 3]
d = dist(f, r); key = lambda x: min(d[v] for v in x)
# stereographic projection from the south pole (the antipode of r)
XY = P[:, :2] / (1 + P[:, 2])[:, None]

tct = tct_run(Model(mode='kt'), f, r, v0); real = tct['real']
order_tct = [tuple(real[v] for v in x) for x in tct['faces']]
order_eb = [tuple(x) for x in eb_order(f, f.index(w))]
c = valence_run(VRec(), f, r, v0, focus='ad'); inv = {v: k for k, v in c['lab'].items()}
order_va = [tuple(inv[v] for v in x) for x in c['faces']]
ball = {k: [x for x in f if key(x) <= k] for k in KS}
for k in KS:                                                   # the TCT prefix of that length is exactly the ball
    assert {frozenset(x) for x in order_tct[:len(ball[k])]} == {frozenset(x) for x in ball[k]}

SH = ['#6a6a6a', '#858585', '#9e9e9e', '#b4b4b4', '#c8c8c8', '#d9d9d9', '#e6e6e6', '#f0f0f0']
shade = lambda x: SH[min(key(x), len(SH) - 1)]
EDGE = '#a8a8a8'; FONT = "font-family='Lato, Helvetica, Arial, sans-serif'"
PW = PH = 330; LW = 230; GAP = 22; TOP = 56; RG = 62
Rw = max(np.linalg.norm(XY[v]) for x in ball[max(KS)] for v in x) * 1.12   # window: the largest ball and a margin
sc = (PW / 2 - 8) / Rw
F = len(f)
Q = lambda ox, oy, p: (ox + PW / 2 + p[0] * sc, oy + PH / 2 - p[1] * sc)


def panel(ox, oy, k, faces_on, title, tag):
    on = {frozenset(x) for x in faces_on}; inb = {frozenset(x) for x in ball[k]}
    s = [f"<clipPath id='c{tag}'><rect x='{ox}' y='{oy}' width='{PW}' height='{PH}' rx='6'/></clipPath>", f"<g clip-path='url(#c{tag})'>"]
    for x in f:
        pts = XY[list(x)]
        if np.linalg.norm(pts, axis=1).min() > Rw * 1.6: continue
        fx = frozenset(x)
        fill = shade(x) if fx in on else ("url(#hatch)" if fx in inb else '#ffffff')
        s.append("<polygon points='" + ' '.join(f"{Q(ox, oy, p)[0]:.1f},{Q(ox, oy, p)[1]:.1f}" for p in pts)
                 + f"' fill='{fill}' stroke='{EDGE}' stroke-width='0.6' stroke-linejoin='round'/>")
    cnt = {}
    for x in ball[k]:
        for e in ((x[0], x[1]), (x[1], x[2]), (x[2], x[0])):
            e = frozenset(e); cnt[e] = cnt.get(e, 0) + 1
    for e, c_ in cnt.items():
        if c_ == 1:
            (x1, y1), (x2, y2) = [Q(ox, oy, XY[v]) for v in e]
            s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#000' stroke-width='2.4' stroke-linecap='round'/>")
    miss = [x for x in ball[k] if frozenset(x) not in on]
    if 0 < len(miss) <= 3:                                    # a few missing faces: ring them so they are seen
        for x in miss:
            cx, cy = np.mean([Q(ox, oy, XY[v]) for v in x], axis=0)
            s.append(f"<circle cx='{cx:.1f}' cy='{cy:.1f}' r='17' fill='none' stroke='#000' stroke-width='2.2'/>")
    cx, cy = Q(ox, oy, XY[r])
    s.append(f"<circle cx='{cx:.1f}' cy='{cy:.1f}' r='4.5' fill='#000'/>")
    s.append(f"<text x='{cx + 8:.1f}' y='{cy - 6:.1f}' font-size='17' font-style='italic' stroke='white' stroke-width='4' paint-order='stroke'>r</text>")
    s.append("</g>")
    s.append(f"<rect x='{ox}' y='{oy}' width='{PW}' height='{PH}' rx='6' fill='none' stroke='#555' stroke-width='1.2'/>")
    if title: s.append(f"<text x='{ox + PW / 2}' y='{oy - 13}' font-size='20' text-anchor='middle'>{title}</text>")
    s.append(f"<text x='{ox + PW - 10}' y='{oy + PH - 10}' font-size='16' text-anchor='end' stroke='white' stroke-width='4' paint-order='stroke'>{len(miss)} of {len(ball[k])} ball faces missing</text>" if miss else
             f"<text x='{ox + PW - 10}' y='{oy + PH - 10}' font-size='16' text-anchor='end' stroke='white' stroke-width='4' paint-order='stroke'>exactly the ball</text>")
    return s


rows = (('TCT', 'the prefix is the ball', order_tct), ('Valence coder', 'adaptive conquest', order_va), ('Edgebreaker', 'CLERS order', order_eb))
W = LW + 3 * PW + 2 * GAP; Hh = TOP + 3 * PH + 2 * RG + 70
s = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {Hh}' width='{W}' height='{Hh}' {FONT}>",
     "<defs><pattern id='hatch' patternUnits='userSpaceOnUse' width='6' height='6' patternTransform='rotate(45)'>"
     "<rect width='6' height='6' fill='white'/><line x1='0' y1='0' x2='0' y2='6' stroke='#000' stroke-width='1.6'/></pattern></defs>",
     "<rect width='100%' height='100%' fill='white'/>"]
for i, (lab, sub, order) in enumerate(rows):
    oy = TOP + i * (PH + RG)
    for j, k in enumerate(KS):
        m = len(ball[k]); ox = LW + j * (PW + GAP)
        title = f"<tspan font-weight='700'>k = {k}</tspan>: the first {m} faces ({100 * m / F:.1f}%)" if i == 0 else ''
        s += panel(ox, oy, k, order[:m], title, f'{i}{j}')
    s.append(f"<text x='{LW - 18}' y='{oy + PH / 2 - 6}' font-size='23' font-weight='700' text-anchor='end'>{lab}</text>")
    s.append(f"<text x='{LW - 18}' y='{oy + PH / 2 + 18}' font-size='16' text-anchor='end'>{sub}</text>")
ly = TOP + 3 * PH + 2 * RG + 22; lx = LW
s.append(f"<text x='{lx}' y='{ly + 15}' font-size='16'>distance of a face's nearest vertex from r:</text>")
for i, c_ in enumerate(SH):
    x = lx + 330 + i * 50
    s.append(f"<rect x='{x}' y='{ly}' width='20' height='20' fill='{c_}' stroke='{EDGE}'/><text x='{x + 25}' y='{ly + 15}' font-size='16'>{i if i < len(SH) - 1 else str(i) + '+'}</text>")
x = lx + 330 + len(SH) * 50 + 20
s.append(f"<rect x='{x}' y='{ly}' width='20' height='20' fill='url(#hatch)' stroke='{EDGE}'/><text x='{x + 26}' y='{ly + 15}' font-size='16'>ball face not yet decoded</text>")
s.append('</svg>')
open(os.path.join(HERE, 'ball_prefix.svg'), 'w').write('\n'.join(s))
subprocess.run(['rsvg-convert', '-w', '2200', os.path.join(HERE, 'ball_prefix.svg'), '-o', os.path.join(HERE, 'ball_prefix.png')], check=True)
miss = lambda o, k: sum(1 for x in ball[k] if frozenset(x) not in {frozenset(y) for y in o[:len(ball[k])]})
print('n', N, 'faces', F, 'ball sizes', [len(ball[k]) for k in KS], 'ecc', max(d.values()),
      'missing va', [miss(order_va, k) for k in KS], 'eb', [miss(order_eb, k) for k in KS],
      'eb position of last ball face', [max(i for i, x in enumerate(order_eb) if key(x) <= k) + 1 for k in KS])
