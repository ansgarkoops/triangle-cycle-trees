"""Hand-built bad families: an apex over a triangulated L-gon (a maximal outerplanar base)."""
import sys
from tct import third_map
from test_all import valid, mirror
from worst import record, price
from edgebreaker import clers

def cone(L, style):
    tris = []
    def split(poly):                       # triangulate polygon (list of vertex ids)
        if len(poly) < 3: return
        if len(poly) == 3: tris.append(tuple(poly)); return
        if style == 'balanced': m = len(poly) // 2
        elif style == 'fan': m = 1 if len(poly) > 3 else 1
        else: m = 1                        # zigzag handled below
        if style == 'zigzag':
            tris.append((poly[0], poly[1], poly[-1])); split(poly[1:]); return
        if style == 'fan':
            tris.append((poly[0], poly[1], poly[2])); split([poly[0]] + poly[2:]); return
        tris.append((poly[0], poly[m], poly[-1]))
        split(poly[:m + 1]); split(poly[m:])
    cyc = list(range(1, L + 1)); split(cyc)
    faces = [(0, cyc[(i + 1) % L], cyc[i]) for i in range(L)] + tris
    try: valid(faces)
    except AssertionError:
        faces = [(0, cyc[(i + 1) % L], cyc[i]) for i in range(L)] + [(a, c, b) for a, b, c in tris]; valid(faces)
    return faces

L = int(sys.argv[1]) if len(sys.argv) > 1 else 255
for style in ('fan', 'zigzag', 'balanced'):
    f = cone(L, style); n = L + 1
    apex = price(record(f, 0, 1), 'C')
    worst = max(price(record(f, r, v0), 'C') for r, v0 in third_map(f))
    eb = sum(1 if x == 'C' else 3 for x in clers(f, 0))
    print(f"cone over {style:8s} {L}-gon (n={n}): code C rooted at apex {apex/n:.2f}, worst root {worst/n:.2f} bits/vertex; Edgebreaker {eb/n:.2f}")
