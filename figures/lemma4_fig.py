# lemma4_fig.py  version 1.0  (2026-12-13): cartoon of Lemma 4 (frontier), four panels going inward, in the style of lemma_figs.py
import math, subprocess
GREY = '#9a9a9a'; LIGHT = '#dcdcdc'; WHITE = '#ffffff'; BLACK = '#000'; EDGE = '#8c8c8c'
FONT = "font-family='Lato, Helvetica, Arial, sans-serif'"
PW, PH, R = 430, 480, 170


def pol(ang, rad, c=(0, 0)):
    return (c[0] + rad * math.cos(math.radians(ang)), c[1] + rad * math.sin(math.radians(ang)))


def angle(p, c=(0, 0)):
    return math.degrees(math.atan2(p[1] - c[1], p[0] - c[0]))


# ---- geometry -------------------------------------------------------------------------------------------
V = {}
OUT = []                                         # the lining of the pocket P, 12 vertices
for k in range(12):
    V[f'b{k}'] = pol(105 + 30 * k, R); OUT.append(f'b{k}')
C1, C2, RL = (-64, 0), (64, 0), 62               # the two disks beyond the frontier touch at z
V['z'] = (0, 0)
L1 = ['z'] + [f'p{i}' for i in range(1, 7)]      # boundary of Q1, CCW from z
for i in range(1, 7):
    V[f'p{i}'] = pol(360 * i / 7, RL, C1)
L2 = ['z'] + [f'q{i}' for i in range(1, 7)]      # boundary of Q2, CCW from z (starting at its leftmost point)
for i in range(1, 7):
    V[f'q{i}'] = pol(180 + 360 * i / 7, RL, C2)
# a spike: the walk goes u, w, u (a sealed loop of length 2)
U_ = 'q4'
V['w'] = pol(angle(V[U_]), 154)

# walk occurrences around the frontier, each with the polar angle used to merge it with the lining
occ = []
occ.append(('z', 90.0))
for v in L1[1:]:
    occ.append((v, angle(V[v]) % 360))
occ.append(('z', 270.0))
for v in L2[1:]:
    a = angle(V[v]) % 360
    a = a if a >= 270 else a + 360
    if v == U_:
        occ += [(v, a - 4), ('w', a), (v, a + 4)]
    else:
        occ.append((v, a))
occ.sort(key=lambda t: t[1])
outer = sorted([(v, (angle(V[v]) - 90) % 360 + 90) for v in OUT], key=lambda t: t[1])


def band(outer, inner):
    """triangulate the band between two closed CCW sequences merged by angle"""
    o = outer + [(outer[0][0], outer[0][1] + 360)]
    n = inner + [(inner[0][0], inner[0][1] + 360)]
    i = j = 0; F = []
    while i < len(o) - 1 or j < len(n) - 1:
        if j < len(n) - 1 and (i == len(o) - 1 or n[j + 1][1] <= o[i + 1][1]):
            F.append((o[i][0], n[j][0], n[j + 1][0])); j += 1
        else:
            F.append((o[i][0], o[i + 1][0], n[j][0])); i += 1
    return F


RING = band(outer, occ)
WALK = list(zip([v for v, _ in occ], [v for v, _ in occ[1:]] + [occ[0][0]]))
LINING = [(OUT[k], OUT[(k + 1) % 12]) for k in range(12)]
# the Y-chord in Q2 cuts off the terminal face q1 q2 q3
YCH = ('q1', 'q3'); TERM = ('q1', 'q2', 'q3')
Q1 = L1; Q2 = [v for v in L2 if v != 'q2']        # the two pockets after the Y-split


def inner_ring(lin, c, k, rad, tag, start=90):
    """a child TC inside the pocket with lining lin: k new vertices on a circle around c"""
    new = []
    for i in range(k):
        V[f'{tag}{i}'] = pol(start + 360 * i / k, rad, c); new.append(f'{tag}{i}')
    oc = [(v, (angle(V[v], c) - start) % 360 + start) for v in lin]
    oc.sort(key=lambda t: t[1])
    ic = [(v, (angle(V[v], c) - start) % 360 + start + 0.5) for v in new]
    return band(oc, ic), new


cQ2 = (C2[0] + 8, C2[1] + 8)
R1, N1 = inner_ring(Q1, C1, 4, 27, 'r', 45)
R2, N2 = inner_ring(Q2, cQ2, 3, 22, 's', 100)
W_ALL = set(V) - set(OUT)


# ---- drawing --------------------------------------------------------------------------------------------
def panel(ox, polys, lines, verts, labels, title, sub):
    s = []
    P = lambda p: (ox + PW / 2 + p[0], 210 - p[1])
    for pts, fill, stroke in polys:
        s.append("<polygon points='" + " ".join(f"{P(q)[0]:.1f},{P(q)[1]:.1f}" for q in pts) +
                 f"' fill='{fill}' stroke='{stroke}' stroke-width='1.2' stroke-linejoin='round'/>")
    for a, b, w in lines:
        (x1, y1), (x2, y2) = P(V[a]), P(V[b])
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{BLACK}' stroke-width='{w}' stroke-linecap='round'/>")
    for v in verts:
        x, y = P(V[v])
        if v in W_ALL:
            s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='6' fill='{WHITE}' stroke='{BLACK}' stroke-width='2.2'/>")
        else:
            s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='5' fill='{BLACK}'/>")
    for pos, txt, size, style in labels:
        x, y = P(pos)
        s.append(f"<text x='{x:.1f}' y='{y:.1f}' font-size='{size}' text-anchor='middle' dominant-baseline='middle' {style} "
                 f"stroke='white' stroke-width='5' paint-order='stroke'>{txt}</text>")
    s.append(f"<text x='{ox + PW / 2}' y='440' font-size='26' font-weight='700' text-anchor='middle'>{title}</text>")
    s.append(f"<text x='{ox + PW / 2}' y='470' font-size='21' text-anchor='middle'>{sub}</text>")
    return s


pts = lambda f: [V[v] for v in f]
IT = "font-style='italic'"
disk = [V[v] for v in OUT]
lining = [(a, b, 5) for a, b in LINING]
walk = [(a, b, 4) for a, b in WALK]
ring_faces = lambda fill: [(pts(f), fill, EDGE) for f in RING]
kfill = lambda fill: [(pts(L1), fill, 'none'), (pts(L2), fill, 'none')]
s = []
# (a) the pocket
s += panel(0, [(disk, LIGHT, 'none')], lining, OUT, [((0, 0), '𝒫', 40, IT), ((0, -48), 'interior vertices W', 19, '')],
           '(a) A pocket 𝒫', 'its lining ∂𝒫 and inside it W')
# (b) the child TC and the frontier
s += panel(PW, [(disk, LIGHT, 'none')] + ring_faces(GREY) + kfill(LIGHT), lining + walk, OUT + list(W_ALL - set(N1) - set(N2)),
           [(C1, '𝒦', 34, IT), (C2, '𝒦', 34, IT)],
           '(b) The child TC T′', 'faces F′ (grey) up to C(T′); 𝒦 is beyond')
# (c) sealing and the Y-split
s += panel(2 * PW, [(disk, LIGHT, 'none')] + ring_faces(GREY) + kfill(LIGHT) + [(pts(TERM), WHITE, 'none')],
           lining + walk + [(YCH[0], YCH[1], 2.2)], OUT + list(W_ALL - set(N1) - set(N2)),
           [(C1, '𝒬₁', 32, IT), ((C2[0] + 12, C2[1] - 8), '𝒬₂', 32, IT),
            ((0, 30), 'z', 24, IT), ((V[U_][0] - 20, V[U_][1] - 4), 'u', 24, IT),
            ((V['w'][0] - 2, V['w'][1] + 22), 'w', 24, IT)],
           '(c) Sealing', 'two disks (pinched at z), the loop uwu')
# (d) one level deeper: F′ is done, the frontier moves inside each new pocket
inner = []
for f in R1 + R2:
    inner.append((pts(f), GREY, EDGE))
s += panel(3 * PW, [(disk, WHITE, 'none')] + [(pts(f), LIGHT, EDGE) for f in RING] + kfill(LIGHT) + [(pts(TERM), WHITE, 'none')]
           + inner + [(pts(N1), WHITE, 'none'), (pts(N2), WHITE, 'none')],
           [(a, b, 2.2) for a, b in LINING] + [(YCH[0], YCH[1], 2.2)] + [(a, b, 5) for a, b in zip(Q1, Q1[1:] + Q1[:1])]
           + [(a, b, 5) for a, b in zip(Q2, Q2[1:] + Q2[:1])]
           + [(a, b, 4) for a, b in zip(N1, N1[1:] + N1[:1])] + [(a, b, 4) for a, b in zip(N2, N2[1:] + N2[:1])],
           OUT + list(W_ALL),
           [],
           '(d) One level deeper', 'each pocket gets its own TC')

W = 4 * PW
svg = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {PH}' width='{W}' height='{PH}' {FONT}>",
       "<rect width='100%' height='100%' fill='white'/>"] + s + ["</svg>"]
open('lemma4.svg', 'w').write('\n'.join(svg))
subprocess.run(['rsvg-convert', '-w', '2200', 'lemma4.svg', '-o', 'lemma4.png'], check=True)
print('ring faces', len(RING), 'walk length', len(WALK))
