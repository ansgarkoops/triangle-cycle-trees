import sys, random, time, numpy as np
from lazy5 import encode5, decode5
from tct import third_map
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from enum_tri import all_triangulations
from test_all import bfs, mirror

def check(f, r, v0):
    c = encode5(f, r, v0); d = decode5(c['syms'])
    lab = c['lab']
    assert {frozenset(lab[v] for v in x) for x in f} == {frozenset(x) for x in d['faces']}, 'decode mismatch'
    assert [e[:-1] for e in c['log']] == [e[:-1] for e in d['log']], 'decoder options differ'
    dist = bfs(f, r)
    assert all(c['depth'][lab[v]] == dist[v] for v in dist), 'depth != distance'
    assert not any(e[0] != 'root' and e[-1][0] in ('J', 'T', 'R') and len(e[-1]) > 1 for e in c['log']), 'position leaked'
    return c

if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    for n in range(4, N + 1):
        t = time.time(); k = 0
        for f in all_triangulations(n):
            for g in (f, mirror(f)):
                for (r, v0) in third_map(g): check(g, r, v0); k += 1
        print(f'lazy5 n={n}: {k} rooted runs OK [{time.time()-t:.0f}s]', flush=True)
    rng = random.Random(5); nr = np.random.default_rng(5); k = 0
    for _ in range(150):
        n = rng.choice([20, 80, 300]); kind = rng.choice('hfs')
        f = sphere_hull(n, nr)
        if kind == 'f': f = flip_mix(f, 30 * n, rng)
        if kind == 's': f = stacked(n, rng)
        check(f, *rng.choice(f)[:2]); k += 1
    for m in (2, 5, 40): check(nested_triangles(m), 0, 1); k += 1
    print(f'lazy5 random OK: {k} runs')
