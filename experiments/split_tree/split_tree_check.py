# split_tree_check.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Check the split-tree theorem on the implementation (lazy2.tct_run, instrumented, unchanged output).
  python3 split_tree_check.py [nmax=9]
Region tree of lazy2:
  * nodes   = queue entries whose start symbol is 'I' (they create vertices), plus the root star;
  * parent  = for a loop sealed in region X: X;  for a sibling cut off in X (chord L(d>=2) or the two
              polygons of a T start): the parent of X  (T entries are transparent);
  * Int(X)  = all vertices created in X and in its descendants.
Theorem (checked here): for every level j (lining vertices at distance j), X -> Int(X) is a bijection
from the level-j nodes onto the connected components of G[{v : d(v) > j}], and it maps parents to
the component one level up that contains it.  Level 0 = root star, Int = V - {r}."""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
import sys, inspect, random, numpy as np
from collections import deque
import lazy2
from enum_tri import all_triangulations
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from test_all import mirror
from graphs2 import bench_graph, KINDS
from model2 import Recorder

SRC = inspect.getsource(lazy2.tct_run)
PATCHES = [
    ("        v = len(deg); nb.append(set()); deg.append(0); fc.append(0); depth.append(dep)",
     "        v = len(deg); nb.append(set()); deg.append(0); fc.append(0); depth.append(dep); _OWN.append(_CUR[0])"),
    ("        P, dep, origin = queue.popleft(); k = len(P); nreg += 1",
     "        P, dep, origin = queue.popleft(); k = len(P); nreg += 1\n"
     "        _CUR[0] = len(_INFO); _INFO.append([_META.get(id(P), ('root', None)), dep - 1, None])"),
    ("        sym = model.start(S, sym)",
     "        sym = model.start(S, sym); _INFO[_CUR[0]][2] = (sym == 'I')"),
    ("        for D in reversed(deferred): queue.appendleft(D)",
     "        for D in deferred: _META[id(D[0])] = ('sib', _CUR[0]); _KEEP.append(D[0])\n"
     "        for D in reversed(deferred): queue.appendleft(D)"),
    ("            for D in reversed(deferred): queue.appendleft(D)",
     "            for D in deferred: _META[id(D[0])] = ('sib', _CUR[0]); _KEEP.append(D[0])\n"
     "            for D in reversed(deferred): queue.appendleft(D)"),
    ("        queue.extend((L, dep + 1, 0) for _, L in loops)",
     "        for _, L in loops: _META[id(L)] = ('child', _CUR[0]); _KEEP.append(L)\n"
     "        queue.extend((L, dep + 1, 0) for _, L in loops)"),
]
import re
for a, b in PATCHES:
    pat = re.compile('^' + re.escape(a) + '$', re.M)
    assert len(pat.findall(SRC)) == 1, a
    SRC = pat.sub(lambda m: b, SRC)
NS = dict(vars(lazy2))
exec(SRC.replace('def tct_run(', 'def tct_run_i(', 1), NS)


def region_tree(f, r, v0):
    st = dict(_OWN=[], _CUR=[-1], _INFO=[], _META={}, _KEEP=[])
    NS.update(st)
    c = NS['tct_run_i'](Recorder(), f, r, v0)
    INFO, OWN = st['_INFO'], st['_OWN']
    real = c['real']
    def eff_parent(e):
        kind, x = INFO[e][0]
        if kind == 'root': return 'ROOT'
        if kind == 'child': return x
        return eff_parent(x)                     # sibling: parent of the entry that cut it
    nodes = [e for e in range(len(INFO)) if INFO[e][2]]
    par = {e: eff_parent(e) for e in nodes}
    for e in nodes: assert par[e] == 'ROOT' or INFO[par[e]][2], 'parent is not a vertex-creating region'
    own = {e: set() for e in nodes}; own['ROOT'] = set()
    for v, e in enumerate(OWN):
        if e == -1: own['ROOT'].add(real[v])     # root star (r and its neighbours)
        else: own[e].add(real[v])
    kids = {}
    for e in nodes: kids.setdefault(par[e], []).append(e)
    Int = {}
    def collect(x):
        s = set(own[x]) if x != 'ROOT' else set()
        for y in kids.get(x, []): s |= collect(y)
        Int[x] = s; return s
    collect('ROOT')
    Int['ROOT'] = Int['ROOT'] | (own['ROOT'] - {r})
    level = {e: INFO[e][1] for e in nodes}; level['ROOT'] = 0
    return nodes, par, Int, level


def components(f, r):
    nb = {}
    for a, b, c in f:
        for u, v in ((a, b), (b, c), (c, a)): nb.setdefault(u, set()).add(v)
    d = {r: 0}; q = deque([r])
    while q:
        u = q.popleft()
        for v in nb[u]:
            if v not in d: d[v] = d[u] + 1; q.append(v)
    comps = {}
    for j in range(max(d.values())):
        seen = set(); out = []
        for s in nb:
            if d[s] > j and s not in seen:
                comp = {s}; stack = [s]; seen.add(s)
                while stack:
                    u = stack.pop()
                    for v in nb[u]:
                        if d[v] > j and v not in seen: seen.add(v); comp.add(v); stack.append(v)
                out.append(frozenset(comp))
        comps[j] = out
    return comps


def check(f, r, v0):
    nodes, par, Int, level = region_tree(f, r, v0)
    comps = components(f, r)
    allnodes = ['ROOT'] + nodes
    for j, cs in comps.items():
        mine = sorted((frozenset(Int[x]) for x in allnodes if level[x] == j), key=sorted)
        assert sorted(cs, key=sorted) == mine, f'level {j}: regions {len(mine)} vs components {len(cs)}'
    assert all(level[x] in comps for x in allnodes), 'region above the last level'
    for e in nodes:
        p = par[e]
        assert level[e] == level[p] + 1 and Int[e] <= Int[p], 'parent mismatch'
    return len(nodes) + 1, sum(1 for e in nodes if sum(1 for x in nodes if par[x] == e) >= 2)


if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    runs = 0
    for n in range(4, nmax + 1):
        for f0 in all_triangulations(n):
            for f in (f0, mirror(f0)):
                for a, b, c in f:
                    for r, v0 in ((a, b), (b, c), (c, a)):
                        check(f, r, v0); runs += 1
        print(f'n={n}: all rooted runs OK (total {runs})', flush=True)
    rng = random.Random(11); nr = np.random.default_rng(11); k = 0
    for it in range(60):
        n = rng.choice([30, 100, 300, 1000]); g = rng.randrange(4)
        f = (sphere_hull(n, nr) if g == 0 else flip_mix(sphere_hull(n, nr), 30 * n, rng) if g == 1
             else stacked(n, rng) if g == 2 else nested_triangles(rng.choice([5, 20, 60])))
        if it % 2: f = mirror(f)
        r, v0, _ = rng.choice(f); check(f, r, v0); k += 1
    print(f'random: {k} graphs OK')
    for kind in KINDS:
        f, r, v0 = bench_graph(kind, 10000)
        nn, splits = check(f, r, v0)
        print(f'benchmark {kind}: {nn} tree nodes, {splits} split nodes: OK', flush=True)
