# lemma_figs.py  version 1.2  (2026-12-13: edges as in the legend of the relations figure: chords thin solid, walk/lining thick; other edges grey): one figure for each lemma of Section 3, in the style of fig5.py
import math, subprocess
GREY = '#808080'; LIGHT = '#d4d4d4'; WHITE = '#ffffff'; BLACK = '#000'; EDGE = '#8c8c8c'   # ordinary edges
FONT = "font-family='Lato, Helvetica, Arial, sans-serif'"
PW, PH, R = 430, 480, 170


def ring(k, start=90):
    return [(R * math.cos(math.radians(start - 360 * i / k)), R * math.sin(math.radians(start - 360 * i / k))) for i in range(k)]


def at(ang, rad):
    return (rad * math.cos(math.radians(ang)), rad * math.sin(math.radians(ang)))


def panel(ox, V, faces, dashed=(), interior=(), labels=None, title='', sub='', thick=()):
    """faces: list of (face, fill); dashed: chords; interior: vertices drawn white (they lie in W);
    thick: boundary edges drawn heavy"""
    s = []
    P = lambda v: (ox + PW / 2 + V[v][0], 210 - V[v][1])
    for f, fill in faces:
        s.append("<polygon points='" + " ".join(f"{P(v)[0]:.1f},{P(v)[1]:.1f}" for v in f) +
                 f"' fill='{fill}' stroke='{EDGE}' stroke-width='1.2' stroke-linejoin='round'/>")
    for u, w in thick:
        (x1, y1), (x2, y2) = P(u), P(w)
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{BLACK}' stroke-width='5' stroke-linecap='round'/>")
    for u, w in dashed:                         # Y-chords: thin solid black, as in the legend of the relations figure
        (x1, y1), (x2, y2) = P(u), P(w)
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{BLACK}' stroke-width='2.2' stroke-linecap='round'/>")
    for v in V:
        x, y = P(v)
        if v in interior:
            s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='7' fill='{WHITE}' stroke='{BLACK}' stroke-width='2.4'/>")
        else:
            s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='5.5' fill='{BLACK}'/>")
    for v, (txt, dx, dy) in (labels or {}).items():
        x, y = P(v)
        s.append(f"<text x='{x + dx:.1f}' y='{y + dy:.1f}' font-size='24' text-anchor='middle' font-style='italic' "
                 f"stroke='white' stroke-width='6' paint-order='stroke'>{txt}</text>")
    s.append(f"<text x='{ox + PW / 2}' y='{440}' font-size='26' font-weight='700' text-anchor='middle'>{title}</text>")
    s.append(f"<text x='{ox + PW / 2}' y='{470}' font-size='21' text-anchor='middle'>{sub}</text>")
    return s


def save(name, panels):
    W = PW * panels[0]
    svg = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {PH}' width='{W}' height='{PH}' {FONT}>",
           "<rect width='100%' height='100%' fill='white'/>"] + panels[1] + ["</svg>"]
    open(name + '.svg', 'w').write('\n'.join(svg))
    subprocess.run(['rsvg-convert', '-w', '2200', name + '.svg', '-o', name + '.png'], check=True)


def lin(k, start=90, name='b'):
    return {f'{name}{i}': p for i, p in enumerate(ring(k, start))}


def bnd(k, name='b'):
    return [(f'{name}{i}', f'{name}{(i + 1) % k}') for i in range(k)]


# ---- Lemma 1: a chordless disk without interior vertices is one face
V = lin(6)
fan = [(('b0', f'b{i}', f'b{i + 1}'), LIGHT) for i in range(1, 5)]
a = panel(0, V, fan, dashed=[('b0', 'b2'), ('b0', 'b3'), ('b0', 'b4')], thick=bnd(6),
          title='(a) No interior vertex', sub='hexagon: ℓ − 3 = 3 chords')
V3 = {f'b{i}': p for i, p in enumerate(ring(3, 90))}
b = panel(PW, V3, [(('b0', 'b1', 'b2'), LIGHT)], thick=bnd(3), title='(b) No chord either', sub='then ℓ = 3: a single face')
save('lemma1', (2, a + b))

# ---- Lemma 2: p-fans in a pocket
V = lin(6)                                     # b0 top, then clockwise: b1 30, b2 -30, b3 -90, b4 -150, b5 150
V.update({'wa': at(60, 72), 'wb': at(-60, 72), 'wc': at(180, 72)})
F = [('b0', 'b1', 'wa'), ('b1', 'b2', 'wb'), ('b1', 'wb', 'wa'), ('b2', 'b3', 'wb'), ('b3', 'b4', 'wc'), ('b3', 'wc', 'wb'),
     ('b4', 'b5', 'wc'), ('b5', 'b0', 'wa'), ('b5', 'wa', 'wc'), ('wa', 'wb', 'wc')]
fanb1 = {('b0', 'b1', 'wa'), ('b1', 'wb', 'wa'), ('b1', 'b2', 'wb')}
faces = [(f, GREY if f in fanb1 else LIGHT) for f in F]
lab = {'b0': ('bᵢ₋₁', -6, -16), 'b1': ('bᵢ', 20, -10), 'b2': ('bᵢ₊₁', 26, 18)}
a = panel(0, V, faces, interior={'wa', 'wb', 'wc'}, labels=lab, thick=bnd(6),
          title='(a) The p-fan at bᵢ', sub='at least two faces; inner vertices in W')
V = lin(6); V['w'] = (0, -20)
F = [('b0', 'b1', 'b2'), ('b0', 'b2', 'w'), ('b2', 'b3', 'w'), ('b3', 'b4', 'w'), ('b4', 'b5', 'w'), ('b5', 'b0', 'w')]
faces = [(f, GREY if f == ('b0', 'b1', 'b2') else LIGHT) for f in F]
b = panel(PW, V, faces, dashed=[('b0', 'b2')], interior={'w'}, labels=lab, thick=bnd(6),
          title='(b) A fan of one face', sub='bᵢ₋₁bᵢ₊₁ would be a chord: excluded')
save('lemma2', (2, a + b))

# ---- Lemma 3: Y-splitting of a disk
V = lin(8, name='L')                           # L0 top, clockwise in steps of 45 degrees
V['p'] = (35, 62); V['q'] = (-48, -48)
F = [('L1', 'L2', 'L3'), ('L4', 'L5', 'L6'),
     ('L7', 'L0', 'p'), ('L0', 'L1', 'p'), ('L1', 'L3', 'p'), ('L3', 'L7', 'p'),
     ('L3', 'L4', 'q'), ('L4', 'L6', 'q'), ('L6', 'L7', 'q'), ('L7', 'L3', 'q')]
faces = [(f, WHITE if f in (('L1', 'L2', 'L3'), ('L4', 'L5', 'L6')) else LIGHT) for f in F]
a = panel(0, V, faces, dashed=[('L1', 'L3'), ('L3', 'L7'), ('L4', 'L6')], interior={'p', 'q'}, thick=bnd(8, 'L'),
          title='A disk Δ and its chords', sub='two terminal faces, two pockets')
save('lemma3', (1, a))
print('ok')
