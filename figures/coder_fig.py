# coder_fig.py  version 1.0  (2026-12-13): the code of Section 7.1 for the TC of fig3.py (Figure 11): face symbols, active path, Y-dissection
"""Reads ex.json (the data of fig3.py), recomputes the face symbols of T_u from its faces and checks them against
its word, then draws (top) one box per face symbol with the active path below every 1-face, and (bottom) the
Y-dissection of the one sealed loop of length >= 3 with its parenthesis groups and cell bits.  python3 coder_fig.py"""
import json, math, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, 'ex.json'))); L = {int(k): v for k, v in D['lab'].items()}
t = D['t']; faces = [(f, k) for f, tc, k in D['faces'] if tc == t and k in '01']
assert ''.join(k for _, k in faces) == D['word'][str(t)]
p0, p1, c0 = D['first'][str(t)]
p, c = p1, c0; path = [c0]; seen = {c0}; steps = []          # (symbol, path after, sealed loop or None)
for f, k in faces[1:]:
    x = next(v for v in f if v not in (p, c))
    if k == '0':
        steps.append(('0', None, None)); p = x; continue
    if x not in seen:
        path.append(x); seen.add(x); steps.append(('N', list(path), None))
    else:
        i = path.index(x); s = len(path) - 1 - i; loop = path[i:] + [x]
        path = path[:i + 1]; steps.append((f'R({s})', list(path), loop))
    c = x
assert (p, c) == (p0, c0) and path == [c0]
lab = lambda v: L.get(v, '?')
loops = [st[2] for st in steps if st[2]]
big = next(lp for lp in loops if len(lp) > 3)[:-1]           # the loop of length >= 3, in walk order from x

FONT = "font-family='Lato, Helvetica, Arial, sans-serif'"; MONO = "font-family='DejaVu Sans Mono, monospace'"
BW, X0, Y0 = 54, 200, 40; CH = 25
W = X0 + len(steps) * BW + 40
out = []
T = lambda x, y, s, size=18, anchor='middle', extra='': out.append(
    f"<text x='{x:.1f}' y='{y:.1f}' font-size='{size}' text-anchor='{anchor}' {extra}>{s}</text>")
T(X0 - 18, Y0 + 27, 'face symbols', 17, 'end'); T(X0 - 18, Y0 + 47, '(F₀ implicit)', 14, 'end', "fill='#555'")
T(X0 - 18, Y0 + 115, 'active path', 17, 'end'); T(X0 - 18, Y0 + 135, 'after each 1-face', 14, 'end', "fill='#555'")
T(X0 - 18, Y0 + 155, '(top = current c)', 14, 'end', "fill='#555'")
for i, (sym, pth, loop) in enumerate(steps):
    x = X0 + i * BW
    one = sym != '0'
    out.append(f"<rect x='{x + 3}' y='{Y0}' width='{BW - 6}' height='40' rx='5' fill='{'#c4c4c4' if one else '#ffffff'}' stroke='#000' stroke-width='{1.4 if one else 0.8}'/>")
    T(x + BW / 2, Y0 + 27, sym, 18 if one else 16, extra=("font-weight='700'" if one else "fill='#666'") + f" {MONO}")
    if not one: continue
    yb = Y0 + 80 + 11 * CH                                     # bottom of the stacks
    for j, v in enumerate(pth):
        y = yb - (j + 1) * CH
        top = j == len(pth) - 1
        out.append(f"<rect x='{x + 9}' y='{y}' width='{BW - 18}' height='{CH - 3}' rx='3' fill='{'#000' if top else '#ececec'}' stroke='#000' stroke-width='0.8'/>")
        T(x + BW / 2, y + 17, lab(v), 16, extra=f"font-style='italic' fill='{'#fff' if top else '#000'}'")
    if loop:
        names = [lab(v) for v in loop]
        txt = ', '.join(names) if len(names) <= 4 else f'{names[0]}, …, {names[-1]}'
        T(x + BW / 2, yb + 24, 'seals', 14, extra="fill='#333'")
        T(x + BW / 2, yb + 42, txt, 14, extra="font-style='italic'")
        T(x + BW / 2, yb + 60, f'length {len(loop) - 1}', 13, extra="fill='#555'")
# bottom: the Y-dissection of the long loop
oy = Y0 + 80 + 11 * CH + 110
T(X0 - 18, oy + 10, 'Y-dissection', 17, 'end'); T(X0 - 18, oy + 30, f'of the loop of length {len(big)}', 14, 'end', "fill='#555'")
names = [lab(v) for v in big]; n = len(big)
chords = [tuple(sorted((names.index(a), names.index(b)))) for a, b in (('e', 'j'), ('f', 'h'), ('f', 'i'), ('f', 'j'))]
cells = [('bcejk', 'pocket', '#d8d8d8'), ('efj', '0', '#fff'), ('fgh', '1', '#d8d8d8'), ('fhi', '0', '#fff'), ('fij', '0', '#fff')]
CX, CY, R = X0 + 150, oy + 130, 115
pos = {nm: (CX + R * math.cos(math.radians(90 + 360 * i / n)), CY - R * math.sin(math.radians(90 + 360 * i / n))) for i, nm in enumerate(names)}
for cl, bit, fill in cells:
    out.append("<polygon points='" + ' '.join(f"{pos[v][0]:.1f},{pos[v][1]:.1f}" for v in cl) + f"' fill='{fill}' stroke='none'/>")
for i in range(n):
    (x1, y1), (x2, y2) = pos[names[i]], pos[names[(i + 1) % n]]
    out.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#000' stroke-width='4' stroke-linecap='round'/>")
for a, b in chords:
    (x1, y1), (x2, y2) = pos[names[a]], pos[names[b]]
    out.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='#000' stroke-width='2' stroke-linecap='round'/>")
for cl, bit, fill in cells:
    cx = sum(pos[v][0] for v in cl) / len(cl); cy = sum(pos[v][1] for v in cl) / len(cl)
    if bit != 'pocket': T(cx, cy + 6, bit, 17, extra=f"font-weight='700' {MONO}")
for nm, (x, y) in pos.items():
    dx, dy = (x - CX) / R, (y - CY) / R
    out.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='4.5' fill='#000'/>")
    T(x + 19 * dx, y + 19 * dy + 6, nm, 18, extra="font-style='italic'")
# parenthesis groups, one per loop vertex in loop order
ncl = {i: sum(1 for a, b in chords if b == i) for i in range(n)}; nop = {i: sum(1 for a, b in chords if a == i) for i in range(n)}
groups = [')' * ncl[i] + '(' * nop[i] for i in range(n)]
gx = CX + R + 90; gy = oy + 70
T(gx, gy - 8, 'parenthesis groups, one per loop vertex in loop order:', 16, 'start')
for i, (nm, g) in enumerate(zip(names, groups)):
    x = gx + i * 62
    T(x + 26, gy + 26, nm, 17, extra="font-style='italic'")
    out.append(f"<rect x='{x}' y='{gy + 34}' width='54' height='32' rx='4' fill='#fff' stroke='#000' stroke-width='0.8'/>")
    T(x + 27, gy + 57, g if g else '·', 17, extra=MONO + ("" if g else " fill='#999'"))
T(gx, gy + 110, 'cell bits, one per triangular cell: fgh → 1 (a pocket), efj, fhi, fij → 0 (terminal faces).', 16, 'start')
T(gx, gy + 136, 'The larger cell b, c, e, j, k is always a pocket and needs no bit.', 16, 'start')
T(gx, gy + 162, 'The loops of length 2 (c, d, c and a, b, a) enclose nothing and add nothing.', 16, 'start')
H = oy + 270
svg = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' {FONT}>",
       "<rect width='100%' height='100%' fill='white'/>"] + out + ['</svg>']
open(os.path.join(HERE, 'coder_example.svg'), 'w').write('\n'.join(svg))
subprocess.run(['rsvg-convert', '-w', '2200', os.path.join(HERE, 'coder_example.svg'), '-o', os.path.join(HERE, 'coder_example.png')], check=True)
print(' '.join(s for s, _, _ in steps)); print('groups', groups)
