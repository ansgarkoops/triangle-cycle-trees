import random, numpy as np
from collections import Counter
from gen import sphere_hull, flip_mix
from tct import third_map
from worst import record, price
from adversary import climb
rng = random.Random(1); nr = np.random.default_rng(1)
n = 120
for label, f in (('random', flip_mix(sphere_hull(n, nr), 30 * n, rng)),):
    w, g = climb(f, 'C', 60 * n, rng)
    for name, faces in (('random start', f), ('adversarial', g)):
        r, v0 = max(third_map(faces), key=lambda d: price(record(faces, *d), 'C'))
        log = record(faces, r, v0); cnt = Counter(); bits = Counter()
        for e in log:
            if e[0] == 'peel':
                s = e[3]; k = 'N' if s[0] == 'N' else 'L1' if s == ('L', 1) else 'P1' if s == ('P', 1) else s[0] + '>=2'
            elif e[0] == 'start': k = 'I' if e[2] == 'I' else 'T'
            else: k = 'root'
            cnt[k] += 1; bits[k] += price([e], 'C')
        tot = sum(bits.values())
        print(f"{name}: {tot/n:.2f} bits/vertex; " + ', '.join(f"{k} x{cnt[k]} ({bits[k]/n:.2f} b/v)" for k in sorted(cnt)))
