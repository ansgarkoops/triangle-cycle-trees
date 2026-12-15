# fig4.py  version 1.2  (2026-12-05): (a) the childside walk of Figure 4 with its Y-chords, (b) its relation graph M(T)
import json, math
D = json.load(open('ex.json')); P = {int(k): v for k, v in D['pos'].items()}; L = {int(k): v for k, v in D['lab'].items()}
exec(open('fig3.py').read().split("t = D['t'];")[0].split("# hand nudges")[1].split('\n', 1)[1])   # same nudged positions as Figure 3
M = D['M']; occ = M['occ']; n = len(occ)
Y = [tuple(e) for e in M['Y']]; Z = [tuple(e) for e in M['Z']]
cells = [(tuple(c), k) for c, k in M['cells']]
# ---- complete M(T) to a MOP: split the polygon along Y and Z, then fan every remaining face from its first occurrence
def norm(e): a, b = e; return (min(a, b), max(a, b))
sides = {norm((i, (i + 1) % n)) for i in range(n)}
diag = [norm(e) for e in Y + Z if norm(e) not in sides]
facesM = [list(range(n))]
for a, b in diag:
    for F in facesM:
        if a in F and b in F:
            i, j = F.index(a), F.index(b)
            if i > j: i, j = j, i
            f1 = F[i:j + 1]; f2 = F[j:] + F[:i + 1]
            facesM.remove(F); facesM += [f1, f2]; break
pcells = [set(c) for c, k in cells if k == 'P']
pbound = [{norm((c[i], c[(i + 1) % len(c)])) for i in range(len(c))} for c, k in cells if k == 'P']
X, C = [], []
for F in facesM:
    if len(F) <= 3: continue
    F = sorted(F); a = F[0]
    for b in F[2:-1]:
        e = norm((a, b))
        inside = any(a in pc and b in pc and e not in pb for pc, pb in zip(pcells, pbound))
        (C if inside else X).append(e)
assert len(diag) + len(X) + len(C) == n - 3, (len(diag), len(X), len(C), n)
print('X', X, 'C', C)
# ---- drawing
W, H = 1080, 500
FONT = "font-family='Lato, Helvetica, Arial, sans-serif'"
s = [f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' width='{W}' height='{H}' {FONT}>", "<rect width='100%' height='100%' fill='white'/>"]
second = set()
seen = set()
for i, v in enumerate(occ):
    if v in seen: second.add(i)
    seen.add(v)
def node(x, y, i, r=12):
    v = occ[i]; dup = i in second
    return (f"<circle cx='{x:.1f}' cy='{y:.1f}' r='{r}' fill='#fff' stroke='{'#555' if dup else '#000'}' stroke-width='1.2'{' stroke-dasharray=\"3 2\"' if dup else ''}/>"
            f"<text x='{x:.1f}' y='{y + 4.5:.1f}' font-size='13' text-anchor='middle' fill='{'#555' if dup else '#000'}'{' text-decoration=\"underline\"' if dup else ''}>{L[v]}</text>")
line = lambda p, q, extra: f"<line x1='{p[0]:.1f}' y1='{p[1]:.1f}' x2='{q[0]:.1f}' y2='{q[1]:.1f}' {extra}/>"
# (a) walk on the coordinates of Figure 3
CX, CY = 250, 235
xs = [P[v][0] for v in occ]; ys = [P[v][1] for v in occ]
mx, my = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2
RAD = min(420 / (max(xs) - min(xs)), 400 / (max(ys) - min(ys)))
pa = lambda v: (CX + (P[v][0] - mx) * RAD, CY - (P[v][1] - my) * RAD)
for a, b in Y: s.append(line(pa(occ[a]), pa(occ[b]), "stroke='#000' stroke-width='1'"))
cnt = {}
for i in range(n):
    e = frozenset((occ[i], occ[(i + 1) % n])); cnt[e] = cnt.get(e, 0) + 1
for e, c in cnt.items():
    p, q = [pa(v) for v in e]
    s.append(line(p, q, "stroke='#000' stroke-width='6.5'") + line(p, q, "stroke='#fff' stroke-width='2.4'") if c == 2 else line(p, q, "stroke='#000' stroke-width='3'"))
done = set()
for i, v in enumerate(occ):
    if v in done: continue
    done.add(v); x, y = pa(v); s.append(node(x, y, i))
s.append(f"<text x='20' y='{H - 18}' font-size='22' font-weight='700'>(a)</text>")
s.append(f"<line x1='505' y1='20' x2='505' y2='{H - 20}' stroke='#888' stroke-width='1.5'/>")
# (b) M(T): occurrences on a circle in walk order (clockwise, as the walk runs in Figure 3)
R2, CX2, CY2 = 175, 760, 215
pb = lambda i: (CX2 + R2 * math.sin(2 * math.pi * i / n), CY2 - R2 * math.cos(2 * math.pi * i / n))
for a, b in X: s.append(line(pb(a), pb(b), "stroke='#000' stroke-width='1' stroke-dasharray='6 4'"))
for a, b in Y: s.append(line(pb(a), pb(b), "stroke='#000' stroke-width='1'"))
for a, b in C: s.append(line(pb(a), pb(b), "stroke='#000' stroke-width='3.5' stroke-linecap='round' stroke-dasharray='0.1 12'"))
for a, b in Z: s.append(line(pb(a), pb(b), "stroke='#000' stroke-width='6.5'") + line(pb(a), pb(b), "stroke='#fff' stroke-width='2.4'"))
for i in range(n): s.append(line(pb(i), pb((i + 1) % n), "stroke='#000' stroke-width='3' stroke-linecap='round'"))
for c, k in cells:
    if k != 'P3': continue
    q = [pb(i) for i in c]; x = sum(a for a, b in q) / 3; y = sum(b for a, b in q) / 3
    ang = math.atan2(y - CY2, x - CX2); lx_, ly_ = CX2 + (R2 + 48) * math.cos(ang), CY2 + (R2 + 48) * math.sin(ang)
    s.append(line((x, y), (lx_ - 10 * math.cos(ang), ly_ - 10 * math.sin(ang)), "stroke='#000' stroke-width='0.8'"))
    s.append(f"<circle cx='{x:.1f}' cy='{y:.1f}' r='2.2' fill='#000'/><text x='{lx_:.1f}' y='{ly_ + 9:.1f}' font-size='14' font-weight='700' text-anchor='middle'><tspan font-style='italic'>B</tspan>=1</text>")
for i in range(n):
    x, y = pb(i); s.append(node(x, y, i))
s.append(f"<text x='525' y='{H - 18}' font-size='22' font-weight='700'>(b)</text>")
# legend, in the order X, Y, Z, A, B, C
lx, ly = 920, 330; rows = [('X', 'auxiliary'), ('Y', 'chord'), ('Z', 'same vertex'), ('A', 'walk edge'), ('B', 'bubble bit'), ('C', 'larger pocket')]
s.append(f"<rect x='{lx - 6}' y='{ly - 20}' width='150' height='{len(rows) * 26 + 14}' fill='#fff' stroke='#000' stroke-width='1'/>")
for i, (k, tname) in enumerate(rows):
    y = ly + i * 26; x1, x2 = lx + 4, lx + 34
    g = {'X': line((x1, y), (x2, y), "stroke='#000' stroke-width='1' stroke-dasharray='6 4'"), 'Y': line((x1, y), (x2, y), "stroke='#000' stroke-width='1'"),
         'Z': line((x1, y), (x2, y), "stroke='#000' stroke-width='6.5'") + line((x1, y), (x2, y), "stroke='#fff' stroke-width='2.4'"),
         'A': line((x1, y), (x2, y), "stroke='#000' stroke-width='3'"), 'B': f"<text x='{(x1 + x2) / 2}' y='{y + 5}' font-size='12' font-weight='700' text-anchor='middle'><tspan font-style='italic'>B</tspan>=1</text>",
         'C': line((x1, y), (x2, y), "stroke='#000' stroke-width='3.5' stroke-linecap='round' stroke-dasharray='0.1 10'")}[k]
    s.append(g + f"<text x='{lx + 42}' y='{y + 5}' font-size='13'>{k}: {tname}</text>")
s.append('</svg>')
open('fig4_relations.svg', 'w').write('\n'.join(s))
json.dump(dict(X=X, C=C), open('mop_xc.json', 'w'))
