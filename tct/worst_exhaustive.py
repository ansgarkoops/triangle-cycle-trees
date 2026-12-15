"""Step 2: exact worst case over every triangulation n = 4..N, every root dart, both orientations."""
import sys, time
from enum_tri import all_triangulations
from test_all import mirror
from tct import third_map
from worst import record, price, CODES
from edgebreaker import clers
N = int(sys.argv[1]) if len(sys.argv) > 1 else 11
print(' n  graphs   runs | worst bits (bits/vertex) per fixed code   | Edgebreaker 4n-9 | worst graph+root for code C')
for n in range(4, N + 1):
    t = time.time(); worst = {c: (-1, None) for c in CODES}; runs = 0; ebw = 0
    for gi, f in enumerate(all_triangulations(n)):
        for g in (f, mirror(f)):
            for (r, v0) in third_map(g):
                log = record(g, r, v0); runs += 1
                for c in CODES:
                    b = price(log, c)
                    if b > worst[c][0]: worst[c] = (b, (gi, r, v0))
            s = clers(g, 0); ebw = max(ebw, sum(1 if x == 'C' else 3 for x in s))
    print(f"{n:2d} {len(all_triangulations(n)) if n < 11 else 1249:6d} {runs:6d} | " +
          '  '.join(f"{c}: {worst[c][0]:3d} ({worst[c][0]/n:.2f})" for c in CODES) +
          f" | {ebw:3d} ({ebw/n:.2f}) | {worst['C'][1]}  [{time.time()-t:.0f}s]", flush=True)
