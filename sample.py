# sample.py  version 1.2  (2026-12-30): docstring names the faces file correctly (sample_<n>_faces.json)
# was: version 1.1  (2026-12-19): TCT statistics on random triangulations from ./flip, one uniformly random root VERTEX each
# (1.0 picked a random dart, which favours high-degree vertices)
"""Usage: python3 sample.py n samples burnin_per_n gap_per_n seed
Writes sample_<n>.json with the same histograms as stats.py (weighting A) plus one summary row per sample,
and sample_<n>_faces.json with every sample's faces (for picking the most average graph)."""
import sys, subprocess, json, random
from collections import defaultdict, Counter
import stats_core as sc

n, S, burn, gap, seed = sys.argv[1:6]
out = subprocess.run(['./flip', n, S, burn, gap, seed], capture_output=True, text=True).stdout
rng = random.Random(int(seed))
H = defaultdict(Counter); rows = []; allfaces = []
cur = []
for line in out.splitlines():
    if line == 'end':
        faces = cur; cur = []
        rot = sc.rotations(faces, False)
        r = rng.choice(sorted(rot)); v0 = rot[r][0]   # a uniform vertex: large random graphs have no symmetry, so this counts every case once
        row = sc.measure(faces, rot, r, v0, 1, H)
        row['root'] = [r, v0]; rows.append(row); allfaces.append(faces)
    elif ' ' in line:
        cur.append(tuple(map(int, line.split())))
json.dump({'hist': {var: {str(x): c for x, c in cnt.items()} for var, cnt in H.items()}, 'rows': rows},
          open('sample_%s.json' % n, 'w'))
json.dump(allfaces, open('sample_%s_faces.json' % n, 'w'))
print('n', n, 'samples', len(rows))
