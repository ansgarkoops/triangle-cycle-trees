import sys, random, time, numpy as np
from gen import sphere_hull, flip_mix
from adversary import climb
code = sys.argv[1]; n = int(sys.argv[2]); steps = int(sys.argv[3])
rng = random.Random(5); nr = np.random.default_rng(5)
t = time.time(); f = flip_mix(sphere_hull(n, nr), 30 * n, rng)
w, g = climb(f, code, steps * n, rng)
print(f"code {code} n={n}: adversarial worst {w/n:.2f} bits/vertex (Edgebreaker {4-9/n:.2f}) [{time.time()-t:.0f}s]", flush=True)
