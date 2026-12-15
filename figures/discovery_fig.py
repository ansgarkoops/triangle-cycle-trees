# discovery_fig.py  version 1.1  (2026-12-14: the TC's base rung drawn in orange): the discovery key of Section 4 and a C-fan, on a cartoon TC
"""A TC (grey) whose childside walk starts at c0 = 1 and passes the pinch vertex z at positions 7 and 15.
The walk returns to z first, which seals the right loop at the occurrence z = 7; two Y-chords at z split it into
three pockets with the same p0 = z, a C-fan, ranked counterclockwise at z. The return to c0 seals the left loop,
one pocket with p0 = c0. Children are ordered by (position of p0 on the walk, rank at p0).  python3 discovery_fig.py"""
import math, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
GREY = '#c4c4c4'; LIGHT = '#ececec'; EDGE = '#8c8c8c'
FONT = "font-family='Lato, Helvetica, Arial, sans-serif'"
V = {}


def pol(a, rad, c=(0, 0)): return (c[0] + rad * math.cos(math.radians(a)), c[1] + rad * math.sin(math.radians(a)))
def ang(p, c=(0, 0)): return math.degrees(math.atan2(p[1] - c[1], p[0] - c[0]))


def band(outer, inner):
    o = outer + [(outer[0][0], outer[0][1] + 360)]; n = inner + [(inner[0][0], inner[0][1] + 360)]
    i = j = 0; F = []
    while i < len(o) - 1 or j < len(n) - 1:
        if j < len(n) - 1 and (i == len(o) - 1 or n[j + 1][1] <= o[i + 1][1]):
            F.append((o[i][0], n[j][0], n[j + 1][0])); j += 1
        else:
            F.append((o[i][0], o[i + 1][0], n[j][0])); i += 1
    return F


R = 230
OUT = [f'b{k}' for k in range(16)]
for k, v in enumerate(OUT): V[v] = pol(101.25 + 22.5 * k, R)
C1, C2, RL = (-96, 0), (100, 0), 94
V['z'] = (0, 0)
L1 = ['z'] + [f'p{i}' for i in range(1, 7)]; L2 = ['z'] + [f'q{i}' for i in range(1, 8)]
for i in range(1, 7): V[f'p{i}'] = pol(360 * i / 7, 96, C1)
for i in range(1, 8): V[f'q{i}'] = pol(180 + 360 * i / 8, RL, C2)
occ = [('z', 90.0)] + [(v, ang(V[v]) % 360) for v in L1[1:]] + [('z', 270.0)]
for v in L2[1:]:
    a = ang(V[v]) % 360; occ.append((v, a if a >= 270 else a + 360))
occ.sort(key=lambda t: t[1])
outer = sorted([(v, (ang(V[v]) - 90) % 360 + 90) for v in OUT], key=lambda t: t[1])
RING = band(outer, occ)
# the childside walk, CCW around the centre, from c0 = p1
walk = L1[1:] + ['z'] + L2[1:] + ['z']                      # p1 … p6, z, q1 … q7, z, then back to p1
pos = {i + 1: w for i, w in enumerate(walk)}
first = {}
for i, w in pos.items(): first.setdefault(w, i)
zpos = [i for i, w in pos.items() if w == 'z']
fan = [['z', 'q1', 'q2', 'q3'], ['z', 'q3', 'q4', 'q5'], ['z', 'q5', 'q6', 'q7']]
left = ['p1', 'p2', 'p3', 'p4', 'p5', 'p6', 'z']
kids = [('u.1', left, (1, 1))] + [(f'u.{j + 2}', fan[j], (zpos[0], j + 1)) for j in range(3)]
assert [k for _, _, k in kids] == sorted(k for _, _, k in kids)

W, H = 1180, 560; OX, OY = 290, 275
P = lambda w: (OX + V[w][0], OY - V[w][1])
s = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' {FONT}>", "<rect width='100%' height='100%' fill='white'/>"]
poly = lambda vs, fill, stroke='none', wd=0: s.append("<polygon points='" + ' '.join(f"{P(w)[0]:.1f},{P(w)[1]:.1f}" for w in vs) +
                                                      f"' fill='{fill}' stroke='{stroke}' stroke-width='{wd}' stroke-linejoin='round'/>")
for f in RING: poly(f, GREY, EDGE, 1)
for name, vs, key in kids: poly(vs, LIGHT)
line = lambda a, b, col, wd: s.append(f"<line x1='{P(a)[0]:.1f}' y1='{P(a)[1]:.1f}' x2='{P(b)[0]:.1f}' y2='{P(b)[1]:.1f}' stroke='{col}' stroke-width='{wd}' stroke-linecap='round'/>")
for i in range(len(OUT)): line(OUT[i], OUT[(i + 1) % len(OUT)], '#000', 2.2)
for i in range(len(walk)): line(walk[i], walk[(i + 1) % len(walk)], '#000', 4.5)
for q in ('q3', 'q5'): line('z', q, '#000', 2.2)                # the two Y-chords at z
BR = next(w for w in next(f for f in RING if 'z' in f and 'p1' in f) if w in OUT)   # base rung: the face closing at c0
assert any(set(f) == {BR, OUT[(OUT.index(BR) + 1) % len(OUT)], 'p1'} for f in RING)  # F0 = (p0, p1, c0) is a 0-face
s.append(f"<line x1='{P(BR)[0]:.1f}' y1='{P(BR)[1]:.1f}' x2='{P('p1')[0]:.1f}' y2='{P('p1')[1]:.1f}' stroke='#d9480f' stroke-width='4.5' stroke-linecap='round'/>")
for w in V:
    X, Y = P(w)
    s.append(f"<circle cx='{X:.1f}' cy='{Y:.1f}' r='{4.5 if w in OUT else 5}' fill='{'#000' if w in OUT else '#fff'}' stroke='#000' stroke-width='1.6'/>")
# walk positions, outside each walk vertex
for i, w in pos.items():
    if w == 'z': continue
    c = C1 if w.startswith('p') else C2
    a = ang(V[w], c); x, y = P(w); x += 20 * math.cos(math.radians(a)); y -= 20 * math.sin(math.radians(a))
    s.append(f"<text x='{x:.1f}' y='{y + 6:.1f}' font-size='16' text-anchor='middle' fill='#333' stroke='{GREY}' stroke-width='4' paint-order='stroke'>{i}</text>")
X, Y = P('z')
s.append(f"<text x='{X}' y='{Y - 22}' font-size='16' text-anchor='middle' fill='#333' stroke='{GREY}' stroke-width='4' paint-order='stroke'>{zpos[1]}</text>")
s.append(f"<text x='{X}' y='{Y + 34}' font-size='16' text-anchor='middle' fill='#333' stroke='{GREY}' stroke-width='4' paint-order='stroke'>{zpos[0]}</text>")
s.append(f"<text x='{X - 13}' y='{Y + 7}' font-size='22' font-style='italic' text-anchor='end'>z</text>")
x, y = P('p1'); s.append(f"<text x='{x - 24}' y='{y - 22}' font-size='19' font-style='italic' text-anchor='middle'>c₀</text>")
# walk direction: a small arrow on the edge p1 -> p2
(x1, y1), (x2, y2) = P('p1'), P('p2'); mx, my = (x1 + x2) / 2, (y1 + y2) / 2; a = math.atan2(y2 - y1, x2 - x1)
pts = [(mx + 11 * math.cos(a), my + 11 * math.sin(a)), (mx + 9 * math.cos(a + 2.5), my + 9 * math.sin(a + 2.5)), (mx + 9 * math.cos(a - 2.5), my + 9 * math.sin(a - 2.5))]
s.append("<polygon points='" + ' '.join(f'{p[0]:.1f},{p[1]:.1f}' for p in pts) + "' fill='#fff' stroke='#000' stroke-width='1.5'/>")
# pocket names and the ranks at z
for name, vs, key in kids:
    cx = sum(V[w][0] for w in vs) / len(vs); cy = sum(V[w][1] for w in vs) / len(vs)
    s.append(f"<text x='{OX + cx:.1f}' y='{OY - cy + 7:.1f}' font-size='20' font-weight='700' text-anchor='middle'>{name}</text>")
for j, vs in enumerate(fan):
    mid = (ang(V[vs[1]]) + ang(V[vs[-1]])) / 2
    x, y = P('z'); x += 34 * math.cos(math.radians(mid)); y -= 34 * math.sin(math.radians(mid))
    s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='11' fill='#fff' stroke='#000' stroke-width='1.2'/><text x='{x:.1f}' y='{y + 5:.1f}' font-size='14' text-anchor='middle'>{j + 1}</text>")
# right: the children in discovery order
TX, TY = 760, 120
s.append(f"<text x='{TX + 150}' y='{TY - 50}' font-size='20' text-anchor='middle'>children of T<tspan font-size='14' dy='4'>u</tspan><tspan dy='-4'>&#160;in discovery order</tspan></text>")
s.append(f"<text x='{TX + 150}' y='{TY - 8}' font-size='22' font-weight='700' font-style='italic' text-anchor='middle'>T<tspan font-size='15' dy='5' font-style='normal'>u</tspan></text>")
for j, (name, vs, key) in enumerate(kids):
    x = TX + j * 100; y = TY + 130
    s.append(f"<path d='M{TX + 150} {TY + 4} V{TY + 50} H{x} V{y - 30}' fill='none' stroke='#000' stroke-width='1.3'/>")
    s.append(f"<rect x='{x - 15}' y='{y - 26}' width='30' height='20' fill='{LIGHT}' stroke='#000' stroke-width='0.8'/>")
    s.append(f"<text x='{x}' y='{y + 18}' font-size='19' font-weight='700' text-anchor='middle'>T<tspan font-size='13' dy='4'>{name}</tspan></text>")
    p0 = 'c₀' if j == 0 else 'z'
    s.append(f"<text x='{x}' y='{y + 50}' font-size='16' text-anchor='middle'>p₀ = <tspan font-style='italic'>{p0}</tspan></text>")
    s.append(f"<text x='{x}' y='{y + 74}' font-size='16' text-anchor='middle'>key ({key[0]}, {key[1]})</text>")
s.append(f"<path d='M{TX + 85} {TY + 222} V{TY + 236} H{TX + 315} V{TY + 222}' fill='none' stroke='#000' stroke-width='1.2'/>")
s.append(f"<text x='{TX + 200}' y='{TY + 258}' font-size='17' text-anchor='middle'>a C-fan: the same p₀, ranked at p₀</text>")
for i, txt in enumerate(['key = (position of p₀ on the walk, rank at p₀)',
                         f'z occurs twice on the walk, at {zpos[0]} and {zpos[1]};',
                         f'the right loop is sealed at the occurrence {zpos[0]}.']):
    s.append(f"<text x='{TX - 30}' y='{TY + 320 + i * 28}' font-size='17'>{txt}</text>")
s.append('</svg>')
open(os.path.join(HERE, 'discovery.svg'), 'w').write('\n'.join(s))
subprocess.run(['rsvg-convert', '-w', '2200', os.path.join(HERE, 'discovery.svg'), '-o', os.path.join(HERE, 'discovery.png')], check=True)
print('walk', walk, 'z at', zpos, 'keys', [k for _, _, k in kids])
