# plantri_suite.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Run every coder on plantri's own output.
   plantri N | python3 plantri_suite.py N DARTS
DARTS = 'all' (every dart, both orientations) or an integer k (k random darts per orientation).
Per rooted run:
  eager TCT (test_all.check_triangulation: round trip, contexts, depth = BFS, Lemma 6,
             literal two-pass discovery order), lazy Y (test_lazy.check),
  peeling coder (test_lazy2.check: identical graph + identical context trace; real arithmetic
             bytes on every 50th run), offset-free prototype lazy5 (test_lazy5.check),
  Theorem 11: code-W bits <= 11n - 24."""
import os
import sys, random, time
from collections import Counter
from enum_tri import read_planar_code
from tct import third_map
from test_all import valid, mirror, check_triangulation
import test_lazy, test_lazy2, test_lazy5
from worst import record, priceW

N = int(sys.argv[1]); darts = sys.argv[2] if len(sys.argv) > 2 else 'all'
rng = random.Random(N); cnt = Counter(); t0 = time.time(); worstW = 0
for f in read_planar_code(sys.stdin.buffer):
    n = valid(f); assert n == N; cnt['graphs'] += 1
    for g in (f, mirror(f)):
        D = list(third_map(g)) if darts == 'all' else rng.sample(list(third_map(g)), int(darts))
        for (r, v0) in D:
            k = cnt['rooted runs']
            check_triangulation(g, r, v0, two_pass=True)
            test_lazy.check(g, r, v0)
            test_lazy2.check(g, r, v0, arith=(k % 50 == 0))
            test_lazy5.check(g, r, v0)
            b = priceW(record(g, r, v0)); assert b <= 11 * n - 24, ('Theorem 11 violated', b)
            worstW = max(worstW, b)
            cnt['rooted runs'] += 1
print(f"n={N}: {cnt['graphs']} plantri triangulations, {cnt['rooted runs']} rooted runs "
      f"({'every dart' if darts == 'all' else darts + ' random darts'}, both orientations): "
      f"eager + two-pass, lazy Y, peeling (+ arithmetic bytes), offset-free, Theorem 11 all OK; "
      f"max code-W bits {worstW} (bound {11*N-24})  [{time.time()-t0:.0f}s]", flush=True)
