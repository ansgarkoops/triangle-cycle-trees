# route_fig.py  version 1.1  (2026-12-14: a small TC tree beside the graph, with the route through it): the distance bound of Section 11.2 on a cartoon triangulation, both paths computed
"""A pocket P (lining thick) with its child TC T (grey, depth k) and, beyond T's frontier, two pockets Q1 and Q2 that
touch at z, each holding two more nested TCs. u and v lie on the deepest rings. The TCT route climbs from u and from
v by rungs (always to the upper neighbour on the next ring out) until it reaches T's childside at x and y, crosses T
by a shortest path inside T's faces, and climbs down. The shortest path between u and v in the drawn graph is computed
by breadth-first search. Both lengths are printed and drawn.  python3 route_fig.py"""
import math, os, subprocess
from collections import deque
HERE = os.path.dirname(os.path.abspath(__file__))
GREY = '#b9b9b9'; LIGHT = '#e3e3e3'; WHITE = '#fff'; EDGE = '#8c8c8c'; BLUE = '#1c6fd1'
FONT = "font-family='Lato, Helvetica, Arial, sans-serif'"

V = {}; LEVEL = {}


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


R = 250
OUT = []
for k in range(18):
    v = f'b{k}'; V[v] = pol(95 + 20 * k, R); LEVEL[v] = -1; OUT.append(v)
C1, C2, RL = (-108, -10), (108, -10), 108
V['z'] = (0, -10); LEVEL['z'] = 0
L1 = ['z'] + [f'p{i}' for i in range(1, 10)]; L2 = ['z'] + [f'q{i}' for i in range(1, 10)]
for i in range(1, 10):
    V[f'p{i}'] = pol(360 * i / 10, RL, C1); LEVEL[f'p{i}'] = 0
    V[f'q{i}'] = pol(180 + 360 * i / 10, RL, C2); LEVEL[f'q{i}'] = 0
occ = [('z', 90.0)] + [(v, ang(V[v]) % 360) for v in L1[1:]] + [('z', 270.0)]
for v in L2[1:]:
    a = ang(V[v]) % 360; occ.append((v, a if a >= 270 else a + 360))
occ.sort(key=lambda t: t[1])
outer = sorted([(v, (ang(V[v]) - 90) % 360 + 90) for v in OUT], key=lambda t: t[1])
T_FACES = band(outer, occ)
FACES = list(T_FACES)
RINGS = {}


def nest(lin, c, tag, scales=(0.7, 0.42), counts=(8, 6), start=90):
    """two nested TCs inside the pocket with lining lin, then a fan to a centre vertex"""
    prev = lin; out = []
    for d, (s, m) in enumerate(zip(scales, counts), 1):
        new = []
        for i in range(m):
            v = f'{tag}{d}_{i}'; V[v] = pol(start + 360 * i / m + 15 * d, RL * s, c); LEVEL[v] = d; new.append(v)
        oc = sorted([(v, (ang(V[v], c) - start) % 360 + start) for v in prev], key=lambda t: t[1])
        ic = sorted([(v, (ang(V[v], c) - start) % 360 + start) for v in new], key=lambda t: t[1])
        FACES.extend(band(oc, ic)); RINGS[(tag, d)] = (new, prev); out.append(new); prev = new
    cv = f'{tag}c'; V[cv] = c; LEVEL[cv] = len(scales) + 1
    FACES.extend((prev[i], prev[(i + 1) % len(prev)], cv) for i in range(len(prev)))
    return out


nest(L1, C1, 'm'); nest(L2, C2, 'n')
adj = {}
for f in FACES:
    for a, b in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
        adj.setdefault(a, set()).add(b); adj.setdefault(b, set()).add(a)


def bfs(s, allowed=None):
    d = {s: 0}; par = {s: None}; q = deque([s])
    while q:
        x = q.popleft()
        for y in adj[x]:
            if y not in d and (allowed is None or y in allowed): d[y] = d[x] + 1; par[y] = x; q.append(y)
    return d, par


def path(par, t):
    out = []
    while t is not None: out.append(t); t = par[t]
    return out[::-1]


# u, v: on the deepest rings, on the side towards z
u = min((v for v in V if v.startswith('m2_')), key=lambda v: (V[v][0] - V['z'][0]) ** 2 + (V[v][1] - V['z'][1] + 40) ** 2)
v = min((w for w in V if w.startswith('n2_')), key=lambda w: (V[w][0] - V['z'][0]) ** 2 + (V[w][1] - V['z'][1] + 40) ** 2)


def climb(s):
    """by rungs, one level out each step, to the highest neighbour on the next ring out"""
    p = [s]
    while LEVEL[p[-1]] > 0:
        p.append(max((y for y in adj[p[-1]] if LEVEL[y] == LEVEL[p[-1]] - 1), key=lambda y: V[y][1]))
    return p


cu, cv = climb(u), climb(v); x, y = cu[-1], cv[-1]
inT = {w for f in T_FACES for w in f}
dT, parT = bfs(x, inT); cross = path(parT, y)
du, paru = bfs(u); sp = path(paru, v)
route = len(cu) - 1 + dT[y] + len(cv) - 1
print('u', u, 'v', v, 'x', x, 'y', y, 'climbs', len(cu) - 1, len(cv) - 1, 'delta_T', dT[y], 'route', route, 'distance', du[v])
assert du[v] <= route

# ---- drawing
W, H = 1180, 690; OX, OY = 330, 300
P = lambda w: (OX + V[w][0], OY - V[w][1])
s = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' {FONT}>", "<rect width='100%' height='100%' fill='white'/>"]
shade = {('m', 1): LIGHT, ('m', 2): '#d0d0d0', ('n', 1): LIGHT, ('n', 2): '#d0d0d0'}
for f in FACES:
    lv = max(LEVEL[w] for w in f)
    fill = GREY if f in T_FACES else ('#f1f1f1' if lv == 1 else '#e2e2e2' if lv == 2 else '#d2d2d2')
    s.append("<polygon points='" + ' '.join(f"{P(w)[0]:.1f},{P(w)[1]:.1f}" for w in f) + f"' fill='{fill}' stroke='{EDGE}' stroke-width='1' stroke-linejoin='round'/>")
line = lambda a, b, col, wd: s.append(f"<line x1='{P(a)[0]:.1f}' y1='{P(a)[1]:.1f}' x2='{P(b)[0]:.1f}' y2='{P(b)[1]:.1f}' stroke='{col}' stroke-width='{wd}' stroke-linecap='round'/>")
for i in range(len(OUT)): line(OUT[i], OUT[(i + 1) % len(OUT)], '#000', 4.5)
for lp in (L1, L2):
    for i in range(len(lp)): line(lp[i], lp[(i + 1) % len(lp)], '#000', 2.6)
polyl = lambda pts, col, wd, extra='': s.append("<polyline points='" + ' '.join(f"{P(w)[0]:.1f},{P(w)[1]:.1f}" for w in pts) +
                                                 f"' fill='none' stroke='{col}' stroke-width='{wd}' stroke-linejoin='round' stroke-linecap='round' {extra}/>")
polyl(sp, BLUE, 7, "stroke-opacity='0.85'")
route_pts = cu + cross[1:] + cv[::-1][1:]
polyl(route_pts, '#fff', 13); polyl(route_pts, '#000', 7)
for w in V:
    X, Y = P(w)
    if LEVEL[w] < 0: s.append(f"<circle cx='{X:.1f}' cy='{Y:.1f}' r='4.5' fill='#000'/>")
    else: s.append(f"<circle cx='{X:.1f}' cy='{Y:.1f}' r='4.5' fill='#fff' stroke='#000' stroke-width='1.6'/>")
lab = lambda w, txt, dx, dy, size=24: s.append(f"<text x='{P(w)[0] + dx:.1f}' y='{P(w)[1] + dy:.1f}' font-size='{size}' font-style='italic' text-anchor='middle' stroke='white' stroke-width='5' paint-order='stroke'>{txt}</text>")
for w, txt in ((u, 'u'), (v, 'v'), (x, 'x'), (y, 'y'), ('z', 'z')):
    dx = -16 if V[w][0] < 0 else 16; dy = 30 if w == 'z' else 30 if w in (u, v) else -12
    lab(w, txt, dx if w != 'z' else 0, dy)
s.append(f"<text x='{OX}' y='{OY - R - 18}' font-size='18' text-anchor='middle'>towards r</text>")
s.append(f"<text x='{OX - R + 40}' y='{OY - R + 60}' font-size='22' font-weight='700' text-anchor='middle'>T</text>")
s.append(f"<text x='{OX - R + 40}' y='{OY - R + 82}' font-size='15' text-anchor='middle'>depth k</text>")
# a small TC tree: the route climbs from the TC of u to T and down to the TC of v
TX, TY = 880, 70
nodes = {'T': (TX, TY, GREY), 'T.1': (TX - 105, TY + 70, '#f1f1f1'), 'T.2': (TX + 105, TY + 70, '#f1f1f1'),
         'T.1.1': (TX - 105, TY + 140, '#e2e2e2'), 'T.2.1': (TX + 105, TY + 140, '#e2e2e2')}
edges = [('T', 'T.1'), ('T', 'T.2'), ('T.1', 'T.1.1'), ('T.2', 'T.2.1')]
s.append(f"<text x='{TX}' y='{TY - 40}' font-size='18' text-anchor='middle'>⋮  towards r</text>")
s.append(f"<line x1='{TX}' y1='{TY - 32}' x2='{TX}' y2='{TY - 13}' stroke='#888' stroke-width='1.3'/>")
for a, b in edges:
    (x1, y1, _), (x2, y2, _) = nodes[a], nodes[b]
    s.append(f"<path d='M{x1} {y1 + 13} V{(y1 + y2) / 2:.0f} H{x2} V{y2 - 13}' fill='none' stroke='#fff' stroke-width='11'/>")
    s.append(f"<path d='M{x1} {y1 + 13} V{(y1 + y2) / 2:.0f} H{x2} V{y2 - 13}' fill='none' stroke='#000' stroke-width='6' stroke-linejoin='round'/>")
for nm, (x, y_, fill) in nodes.items():
    s.append(f"<rect x='{x - 34}' y='{y_ - 13}' width='68' height='26' rx='5' fill='{fill}' stroke='#000' stroke-width='1.2'/>")
    s.append(f"<text x='{x}' y='{y_ + 6}' font-size='17' font-style='italic' text-anchor='middle'>{nm}</text>")
s.append(f"<text x='{TX - 105}' y='{TY + 180}' font-size='18' text-anchor='middle'>introduces <tspan font-style='italic'>u</tspan></text>")
s.append(f"<text x='{TX + 105}' y='{TY + 180}' font-size='18' text-anchor='middle'>introduces <tspan font-style='italic'>v</tspan></text>")
for i, lab in enumerate(('k', 'k + 1', 'k + 2')):
    s.append(f"<text x='{TX - 165}' y='{TY + 6 + 70 * i}' text-anchor='end' font-size='16' fill='#555'>depth {lab}</text>")
s.append(f"<text x='{TX + 48}' y='{TY + 6}' font-size='15' fill='#333'>cross here</text>")
# legend and the two lengths
lx, ly = 640, 330
items = [('#000', 7, 'TCT route: climb from u to x by rungs,'),
         (None, 0, f'cross T from x to y inside its faces, climb down to v'),
         (BLUE, 7, f'a shortest path: d(u, v) = {du[v]}')]
for i, (col, wd, txt) in enumerate(items):
    yy = ly + i * 36 + (14 if i == 2 else 0)
    if col: s.append(f"<line x1='{lx}' y1='{yy}' x2='{lx + 46}' y2='{yy}' stroke='{col}' stroke-width='{wd}' stroke-linecap='round'/>")
    s.append(f"<text x='{lx + 60}' y='{yy + 6}' font-size='19'>{txt}</text>")
yy = ly + 3 * 44 + 30
for i, line_ in enumerate([f'route length = (d(u) − k) + (d(v) − k) + δ_T(x, y)',
                           f'                    = {len(cu) - 1} + {len(cv) - 1} + {dT[y]} = {route} ≥ d(u, v) = {du[v]}',
                           '',
                           'Lower bound: (d(u) − k) + (d(v) − k) = ' + f'{len(cu) - 1 + len(cv) - 1},',
                           'since the linings of the two pockets separate u from v.',
                           'The error sits only in the crossing at depth k.']):
    s.append(f"<text x='{lx}' y='{yy + i * 28}' font-size='19' xml:space='preserve'>{line_}</text>")
s.append('</svg>')
open(os.path.join(HERE, 'route.svg'), 'w').write('\n'.join(s))
subprocess.run(['rsvg-convert', '-w', '2200', os.path.join(HERE, 'route.svg'), '-o', os.path.join(HERE, 'route.png')], check=True)
