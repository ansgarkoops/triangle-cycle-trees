import math, subprocess
GREY = '#808080'; LIGHT = '#c0c0c0'; WHITE = '#ffffff'; BLACK = '#000'
FONT = "font-family='Lato, Helvetica, Arial, sans-serif'"
PW, PH, R = 430, 470, 175   # panel width/height, lining radius

def ring(k, start=90):
    return [(R * math.cos(math.radians(start - 360 * i / k)), R * math.sin(math.radians(start - 360 * i / k))) for i in range(k)]

def panel(ox, oy, V, tc, cells, walk, twice, interior, labels, title, sub):
    s = []
    P = lambda v: (ox + PW / 2 + V[v][0], oy + 215 - V[v][1])
    poly = lambda f, fill: "<polygon points='" + " ".join(f"{P(v)[0]:.1f},{P(v)[1]:.1f}" for v in f) + f"' fill='{fill}' stroke='{BLACK}' stroke-width='1.6' stroke-linejoin='round'/>"
    for f in tc: s.append(poly(f, GREY))
    for f, fill in cells: s.append(poly(f, fill))
    for f in interior: s.append(poly(f, LIGHT))
    for i in range(len(walk) - 1):
        (x1, y1), (x2, y2) = P(walk[i]), P(walk[i + 1])
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{BLACK}' stroke-width='9' stroke-linecap='round'/>")
    for u, w in twice:
        (x1, y1), (x2, y2) = P(u), P(w)
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{BLACK}' stroke-width='13' stroke-linecap='round'/>")
        s.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{WHITE}' stroke-width='6' stroke-linecap='round'/>")
    for v in V:
        x, y = P(v)
        s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='5' fill='{BLACK}'/>")
    for v, (txt, dx, dy, size) in labels.items():
        x, y = P(v)
        s.append(f"<text x='{x + dx:.1f}' y='{y + dy:.1f}' font-size='{size}' text-anchor='middle' font-style='italic' stroke='white' stroke-width='6' paint-order='stroke'>{txt}</text>")
    s.append(f"<text x='{ox + PW / 2}' y='{oy + 432}' font-size='26' font-weight='700' text-anchor='middle'>{title}</text>")
    s.append(f"<text x='{ox + PW / 2}' y='{oy + 462}' font-size='21' text-anchor='middle'>{sub}</text>")
    return s

def lining(L):
    return {f'L{i}': p for i, p in enumerate(L)}

out = []
# (a) wheel
L = ring(6); V = lining(L); V['s'] = (0, 0)
tc = [(f'L{i}', f'L{(i + 1) % 6}', 's') for i in range(6)]
out += panel(0, 0, V, tc, [], [], [], [], {'s': ('s', 20, -12, 24)}, '(a) Wheel', 'walk = (s), word 000000')

# (b) doubled edge u w u
L = ring(6); V = lining(L); V['u'] = (-48, 0); V['w'] = (48, 0)
# L0 top, L1,L2 right, L3 bottom, L4,L5 left
tc = [('L0', 'L1', 'w'), ('L1', 'L2', 'w'), ('L2', 'L3', 'w'), ('L3', 'w', 'u'), ('L3', 'L4', 'u'), ('L4', 'L5', 'u'), ('L5', 'L0', 'u'), ('L0', 'u', 'w')]
out += panel(PW, 0, V, tc, [], [], [('u', 'w')], [], {'u': ('u', -4, -16, 24), 'w': ('w', 4, -16, 24)}, '(b) Doubled edge', 'walk u, w, u: loop of length 2')

# (c) pinch at z, two triangle loops
L = ring(8); V = lining(L)
# L0 top(90), L1 45, L2 0, L3 -45, L4 bottom, L5 -135, L6 180, L7 135
V.update({'z': (0, 0), 'd': (78, 46), 'c': (78, -46), 'a': (-78, 46), 'b': (-78, -46), 'q': (-50, 0)})
tc = [('L0', 'd', 'z'), ('L0', 'z', 'a'), ('L0', 'L1', 'd'), ('L1', 'L2', 'd'), ('L2', 'c', 'd'), ('L2', 'L3', 'c'), ('L3', 'L4', 'c'),
      ('L4', 'c', 'z'), ('L4', 'z', 'b'), ('L4', 'L5', 'b'), ('L5', 'L6', 'b'), ('L6', 'b', 'a'), ('L6', 'L7', 'a'), ('L7', 'L0', 'a')]
cells = [(('z', 'c', 'd'), WHITE)]
interior = [('q', 'z', 'a'), ('q', 'a', 'b'), ('q', 'b', 'z')]
walk = ['a', 'z', 'd', 'c', 'z', 'b', 'a']
labels = {'z': ('z', 0, -16, 24), 'a': ('a', -8, -12, 22), 'b': ('b', -8, 28, 22), 'c': ('c', 8, 28, 22), 'd': ('d', 8, -12, 22)}
s = panel(2 * PW, 0, V, tc, cells, walk, [], interior, labels, '(c) Pinch', 'z visited twice: two loops')
cx = 2 * PW + PW / 2
s.append(f"<text x='{cx + 52:.0f}' y='{215 + 8:.0f}' font-size='19' font-weight='700' text-anchor='middle'><tspan font-style='italic'>B</tspan>=0</text>")
out += s

# (d) loop of length 4 with a Y-chord
L = ring(6); V = lining(L)
# L0 90, L1 30, L2 -30, L3 -90, L4 -150, L5 150
V.update({'a': (0, 70), 'b': (70, 0), 'c': (0, -70), 'd': (-70, 0), 'q': (-30, 0)})
tc = [('L5', 'L0', 'a'), ('L0', 'L1', 'a'), ('L1', 'b', 'a'), ('L1', 'L2', 'b'), ('L2', 'c', 'b'), ('L2', 'L3', 'c'), ('L3', 'L4', 'c'),
      ('L4', 'd', 'c'), ('L4', 'L5', 'd'), ('L5', 'a', 'd')]
cells = [(('a', 'b', 'c'), WHITE)]
interior = [('q', 'a', 'c'), ('q', 'c', 'd'), ('q', 'd', 'a')]
walk = ['a', 'b', 'c', 'd', 'a']
labels = {'a': ('a', 0, -14, 22), 'b': ('b', 18, 8, 22), 'c': ('c', 0, 30, 22), 'd': ('d', -18, 8, 22)}
s = panel(3 * PW, 0, V, tc, cells, walk, [], interior, labels, '(d) Y-chord', 'loop a, b, c, d split along ac')
cx = 3 * PW + PW / 2
s.append(f"<text x='{cx + 26:.0f}' y='{215 + 8:.0f}' font-size='19' font-weight='700' text-anchor='middle'><tspan font-style='italic'>B</tspan>=0</text>")
out += s

W, H = 4 * PW, 480
svg = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' {FONT}>", "<rect width='100%' height='100%' fill='white'/>"] + out + ["</svg>"]
open('fig5_cases.svg', 'w').write("\n".join(svg))
subprocess.run(['rsvg-convert', '-z', '1.5', '-o', 'fig5_cases.png', 'fig5_cases.svg'], check=True)
print('ok')
