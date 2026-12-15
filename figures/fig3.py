# fig3.py  version 1.3  (2026-12-14: workspace path replaced by the script's own folder; drawing unchanged)
import json, math
D = json.load(open('ex.json')); P = {int(k): v for k, v in D['pos'].items()}; L = {int(k): v for k, v in D['lab'].items()}
# hand nudges for the crowded wheel around n and the spur at a (planarity checked below)
NUDGE = {'f': (-0.30, -0.49), 'g': (-0.44, -0.80), 'h': (-0.63, -0.53), 'a': (0.225, 0.835), 'b': (0.255, 0.635)}
inv = {v: k for k, v in L.items()}
for name, xy in NUDGE.items(): P[inv[name]] = list(xy)
P[inv['n']] = [sum(P[inv[c]][i] for c in 'fgh') / 3 for i in (0, 1)]
t = D['t']; kids = D['kids']; walk = D['walk']; ps = D['ps']
G0, G1 = '#c4c4c4', '#ececec'                      # this TC (odd depth) and its children (even depth), as in Figure 2
col = {t: G0, **{c: G1 for c in kids}}
RAD = 200; CX, CY = 260, 255
pt = lambda v: (CX + P[v][0] * RAD, CY - P[v][1] * RAD)
W, H = 1000, 520
FONT = "font-family='Lato, Helvetica, Arial, sans-serif'"
s = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' {FONT}>", "<rect width='100%' height='100%' fill='white'/>"]
# faded rungs outwards: the triangulation continues beyond the parentside
s.append(f"<defs><radialGradient id='fd' gradientUnits='userSpaceOnUse' cx='{CX}' cy='{CY}' r='{RAD*1.32}'><stop offset='0.75' stop-color='#555' stop-opacity='1'/><stop offset='1' stop-color='#555' stop-opacity='0'/></radialGradient></defs>")
m = len(ps)
for i, v in enumerate(ps):
    x, y = pt(v)
    for da in (-0.5, 0.5):
        a = math.atan2(-(y - CY), x - CX) + da * 2 * math.pi / m * 0.9
        x2, y2 = CX + RAD * 1.3 * math.cos(a), CY - RAD * 1.3 * math.sin(a)
        s.append(f"<line x1='{x:.1f}' y1='{y:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='url(#fd)' stroke-width='1.1'/>")
import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tct_viz import hull_graph
_fs = {frozenset(f): f for f in hull_graph(80, seed=1)[0]}
def _ar(f):
    (x1, y1), (x2, y2), (x3, y3) = [P[v] for v in f]; return (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1)
assert all(_ar(_fs[frozenset(f)]) > 0 for f, _, _ in D['faces']), 'nudge broke planarity'
poly = lambda f, fill: "<polygon points='" + ' '.join(f"{pt(v)[0]:.1f},{pt(v)[1]:.1f}" for v in f) + f"' fill='{fill}' stroke='#222' stroke-width='1' stroke-linejoin='round'/>"
for f, tc, k in D['faces']:
    s.append(poly(f, col[tc] if k in '01' else '#ffffff'))
# childside walk of this TC, thick; edges walked twice doubled
cnt = {}
for i in range(len(walk)):
    e = frozenset((walk[i], walk[(i + 1) % len(walk)])); cnt[e] = cnt.get(e, 0) + 1
for e, c in cnt.items():
    (x1, y1), (x2, y2) = [pt(v) for v in e]
    if c == 2:
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#000' stroke-width='6.5'/><line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#fff' stroke-width='2.4'/>")
    else:
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#000' stroke-width='3'/>")
# bits
for f, tc, k in D['faces']:
    if k not in '01': continue
    q = [pt(v) for v in f]; cx = sum(x for x, y in q) / 3; cy = sum(y for x, y in q) / 3
    s.append(f"<text x='{cx:.1f}' y='{cy + 4:.1f}' font-size='11' font-weight='700' text-anchor='middle'>{k}</text>")
# base rungs: this TC and each child
for u in [t] + kids:
    p0, p1, c0 = D['first'][str(u)]
    (x1, y1), (x2, y2) = pt(p0), pt(c0)
    s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#d9480f' stroke-width='4.5' stroke-linecap='round'/>")
for v in P:
    x, y = pt(v)
    if v in L:
        s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='9.5' fill='#fff' stroke='#000' stroke-width='1.2'/><text x='{x:.1f}' y='{y + 4.5:.1f}' font-size='12.5' text-anchor='middle'>{L[v]}</text>")
    else:
        s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='4' fill='#000'/>")
# tree, as in Figure 2: no boxes, a child hangs from the underlined 1-face of its parent
TX = 790; FS = 16; CW = FS * 0.602
wt = D['word'][str(t)]
nodes = {t: (TX, 175, 'u', wt, G0), kids[0]: (TX - 120, 305, 'u.1', D['word'][str(kids[0])], G1),
         kids[1]: (TX + 120, 305, 'u.2', D['word'][str(kids[1])], G1)}
def dx(u, k):
    x, y, _, w, _ = nodes[u]; return x - len(w) * CW / 2 + (k - 0.5) * CW
s.append(f"<text x='{TX}' y='{95}' font-size='16' text-anchor='middle'>⋮</text><line x1='{TX}' y1='{104}' x2='{TX}' y2='{142}' stroke='#888' stroke-width='1.3'/>")
for c in kids:
    k = D['hang'][str(c)]; ux = dx(t, k); uy = nodes[t][1] + 14; x2, y2 = nodes[c][:2]; top = y2 - 30
    s.append(f"<line x1='{ux - CW/2 + 0.5:.1f}' y1='{uy}' x2='{ux + CW/2 - 0.5:.1f}' y2='{uy}' stroke='#000' stroke-width='2'/>")
    s.append(f"<path d='M{ux:.1f} {uy} V{(uy + top)/2:.1f} H{x2} V{top}' fill='none' stroke='#000' stroke-width='1.3'/>")
for u, (x, y, addr, w, cc) in nodes.items():
    s.append(f"<text x='{x}' y='{y - 12}' font-size='16' font-weight='700' font-style='italic' text-anchor='middle'>T<tspan font-size='12' dy='4' font-style='normal'>{addr}</tspan></text>")
    s.append(f"<text x='{x}' y='{y + 10}' font-size='{FS}' text-anchor='middle' font-family='DejaVu Sans Mono, monospace'>{w}</text>")
    s.append(f"<rect x='{x - len(w) * CW / 2 - 22:.1f}' y='{y - 3}' width='13' height='13' fill='{cc}' stroke='#000' stroke-width='0.8'/>")
for y, lab in [(175, 'depth k'), (305, 'depth k + 1')]:
    s.append(f"<text x='{TX - 250}' y='{y + 5}' font-size='12' fill='#555'>{lab}</text>")
s.append('</svg>')
open('fig3_deep.svg', 'w').write('\n'.join(s))
