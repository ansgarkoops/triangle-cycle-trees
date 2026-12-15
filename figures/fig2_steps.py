# fig2_steps.py  version 3.4  (2026-12-13: base rungs solid orange instead of dashed; no other dashed lines, so dashes mean X-edges only)
"""Figure 2 filled in face by face, no panel numbers or captions.
python3 fig2_steps.py 2x8 : 16 panels, one face each (4 of T0, 9 of T1, 3 of T2)
python3 fig2_steps.py 3x5 : 15 panels, T2's last face left blank
Same geometry, names, greys and bits as fig2d.py. Writes fig2_steps_<layout>.svg."""
import sys
LAYOUT = sys.argv[1] if len(sys.argv) > 1 else '3x5'
ROWS, COLS = map(int, LAYOUT.split('x'))
import json

D = json.load(open('ex3.json')); P = {k: tuple(v) for k, v in D['P'].items()}
ren = {'r': 'r', 'b': 'a', 'a': 'b', 'd': 'c', 'c': 'd', 'j': 'e', 'k': 'f', 'f': 'g', 'g': 'h', 'h': 'i', 'i': 'j', 'e': 'k'}
old = {v: k for k, v in ren.items()}                      # displayed name -> internal name
F0, F1, F2 = '#c4c4c4', '#ececec', '#ececec'             # T_root light grey, T1 and T2 very light grey

# faces in displayed names, in traversal order: (face, bit, colour, TC label)
ROOT = [(('r', 'a', 'b'), '1'), (('r', 'b', 'c'), '1'), (('r', 'c', 'd'), '1'), (('r', 'd', 'a'), '1')]
T1 = [(('a', 'b', 'i'), '0'), (('b', 'i', 'h'), '1'), (('b', 'h', 'g'), '1'), (('b', 'g', 'd'), '0'),
      (('d', 'g', 'f'), '1'), (('d', 'f', 'e'), '1'), (('d', 'e', 'a'), '0'), (('a', 'e', 'j'), '1'), (('a', 'j', 'i'), '1')]
T2 = [(('b', 'c', 'k'), '0'), (('c', 'd', 'k'), '0'), (('d', 'b', 'k'), '0')]
ALL = [f for f, _ in ROOT + T1 + T2]
COL = {}
for f, _ in ROOT: COL[f] = F0
for f, _ in T1: COL[f] = F1
for f, _ in T2: COL[f] = F2
T2F = {f for f, _ in T2}
BIT = {f: b for f, b in ROOT + T1 + T2}

# the panels: (faces coloured so far, current faces, extra marks)
panels = []
done = []
for f, b in ROOT:
    done.append(f); panels.append((list(done), [f], {'rung': ('r', 'a')}))
for f, b in T1:
    done.append(f); panels.append((list(done), [f], {'rung': ('a', 'i'), 'chord': ('b', 'd')}))
t2 = [f for f, _ in T2]
steps = [[t2[0]], [t2[1]], [t2[2]]] if ROWS * COLS >= 16 else [[t2[0]], [t2[1]]]
for cur in steps:
    done += cur; panels.append((list(done), cur, {'rung': ('b', 'k'), 'chord': ('b', 'd')}))
assert len(panels) == ROWS * COLS, (len(panels), LAYOUT)

# geometry: only the inner part (r, its link, T1 ring, the hexagon)
S = 22
xs = [P[old[v]][0] for v in 'rabcdefghijk']; ys = [P[old[v]][1] for v in 'rabcdefghijk']
minx, maxx, miny, maxy = min(xs), max(xs), min(ys), max(ys)
PW, PH, CAP = 320, 300, 0                                 # panel size, caption band
def pt(v, ox, oy):
    x, y = P[old[v]]
    return ox + PW / 2 + (x - (minx + maxx) / 2) * S * 1.18, oy + PH / 2 - (y - (miny + maxy) / 2) * S * 1.18


def panel(k, ox, oy):
    coloured, current, extra = panels[k]
    s = [f"<rect x='{ox + 4}' y='{oy + 4}' width='{PW - 8}' height='{PH + CAP - 8}' fill='none' stroke='#bbb' stroke-width='0.8' rx='6'/>"]
    poly = lambda f: ' '.join(f"{x:.1f},{y:.1f}" for x, y in (pt(v, ox, oy) for v in f))
    for f in ALL:                                          # all faces as a white wire frame
        s.append(f"<polygon points='{poly(f)}' fill='#fff' stroke='#999' stroke-width='0.8' stroke-linejoin='round'/>")
    if extra.get('pockets'):                               # the two pockets just found
        hexa = 'M' + ' L'.join(f"{x:.1f},{y:.1f}" for x, y in (pt(v, ox, oy) for v in 'efghij')) + ' Z'
        tri = 'M' + ' L'.join(f"{x:.1f},{y:.1f}" for x, y in (pt(v, ox, oy) for v in 'adb')) + ' Z'
        s.append(f"<path d='{hexa} {tri}' fill='{F1}' fill-opacity='0.55' fill-rule='evenodd' stroke='none'/>")
        s.append(f"<polygon points='{poly(('b', 'c', 'd'))}' fill='{F2}' fill-opacity='0.55' stroke='none'/>")
    for f in coloured:
        s.append(f"<polygon points='{poly(f)}' fill='{COL[f]}' stroke='#222' stroke-width='0.9' stroke-linejoin='round'/>")
    for f in current:
        s.append(f"<polygon points='{poly(f)}' fill='none' stroke='#000' stroke-width='2.6' stroke-linejoin='round'/>")
    if 'chord' in extra:
        (x1, y1), (x2, y2) = pt(extra['chord'][0], ox, oy), pt(extra['chord'][1], ox, oy)
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#000' stroke-width='2.2'/>")
    if 'rung' in extra:
        (x1, y1), (x2, y2) = pt(extra['rung'][0], ox, oy), pt(extra['rung'][1], ox, oy)
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#d9480f' stroke-width='3.6' stroke-linecap='round'/>")
    for f in coloured:                                     # bits of the faces placed so far
        q = [pt(v, ox, oy) for v in f]; cx = sum(x for x, y in q) / 3; cy = sum(y for x, y in q) / 3
        white = False
        fs = 9 if f in T2F else 11
        s.append(f"<text x='{cx:.1f}' y='{cy + 3:.1f}' font-size='{fs}' font-weight='700' text-anchor='middle' fill='{'#fff' if white else '#000'}'>{BIT[f]}</text>")
    for v in 'rabcdefghijk':
        x, y = pt(v, ox, oy)
        if v == 'r':
            s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='8' fill='#000'/><text x='{x:.1f}' y='{y + 4:.1f}' font-size='10' font-weight='700' fill='#fff' text-anchor='middle'>r</text>")
        else:
            s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='7.5' fill='#fff' stroke='#000' stroke-width='1'/><text x='{x:.1f}' y='{y + 3.5:.1f}' font-size='10' text-anchor='middle'>{v}</text>")
    return s


W, H = COLS * PW, ROWS * (PH + CAP)
out = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' font-family='Lato, Helvetica, Arial, sans-serif'>",
       "<rect width='100%' height='100%' fill='white'/>"]
for k in range(ROWS * COLS):
    out += panel(k, (k % COLS) * PW, (k // COLS) * (PH + CAP))
out.append('</svg>')
open(f'fig2_steps_{LAYOUT}.svg', 'w').write('\n'.join(out))
