# enum_tri.py  version 1.0  (2026-12-15): exhaustive triangulations of the sphere by breadth-first search of the flip graph; read_planar_code for plantri output
"""Exhaustive triangulations of the sphere, up to isomorphism (mirror images identified),
by breadth-first search of the flip graph (Wagner: the flip graph is connected).
Counts must match plantri / OEIS A000109: n=4..12 -> 1,1,2,5,14,50,233,1249,7595.

Also: reader for plantri's planar_code, so `plantri N | python3 test_all.py --plantri`
runs the identical tests on plantri's own output."""
import sys
from collections import deque
from tct import third_map

A000109 = {3: 1, 4: 1, 5: 1, 6: 2, 7: 5, 8: 14, 9: 50, 10: 233, 11: 1249, 12: 7595, 13: 49566}


def rotation(faces):
    T = third_map(faces)
    rot = {}
    for (u, v) in T:
        rot.setdefault(u, {})[v] = T[(u, v)]      # next neighbour CCW after v around u
    return rot


def canon(faces):
    rot = rotation(faces)
    rev = {u: {w: v for v, w in d.items()} for u, d in rot.items()}
    best = None
    for R in (rot, rev):
        for u in R:
            for v in R[u]:
                lab = {u: 0}; order = [u]; first = {u: v}; code = []
                q = 0
                while q < len(order):
                    x = order[q]; q += 1
                    y = first[x]; start = y
                    while True:
                        if y not in lab:
                            lab[y] = len(order); order.append(y); first[y] = x
                        code.append(lab[y])
                        y = R[x][y]
                        if y == start: break
                    code.append(-1)
                    if best is not None and code > best[:len(code)]: break
                else:
                    t = tuple(code)
                    if best is None or t < best: best = t
                    continue
    return best


def flips(faces):
    fs = set(faces); T = third_map(faces)
    adj = {}
    for (u, v) in T: adj.setdefault(u, set()).add(v)
    done = set()
    for (a, b) in T:
        if (b, a) in done: continue
        done.add((a, b))
        c, d = T[(a, b)], T[(b, a)]
        if c == d or d in adj[c]: continue
        f1 = next(f for f in ((a, b, c), (b, c, a), (c, a, b)) if f in fs)
        f2 = next(f for f in ((b, a, d), (a, d, b), (d, b, a)) if f in fs)
        yield list((fs - {f1, f2}) | {(a, d, c), (b, c, d)})


def seed(n):
    faces = {(0, 1, 2), (0, 2, 3), (0, 3, 1), (1, 3, 2)}
    for v in range(4, n):
        a, b, c = min(faces); faces.discard((a, b, c))
        faces |= {(a, b, v), (b, c, v), (c, a, v)}
    return list(faces)


def all_triangulations(n):
    if n == 3: return [[(0, 1, 2), (0, 2, 1)]]
    s = seed(n); seen = {canon(s): s}; q = deque([s])
    while q:
        f = q.popleft()
        for g in flips(f):
            k = canon(g)
            if k not in seen: seen[k] = g; q.append(g)
    return list(seen.values())


def read_planar_code(stream):
    """plantri -p / default triangulation output in planar_code (neighbours clockwise)"""
    data = stream.read()
    assert data.startswith(b'>>planar_code'), 'expected planar_code header'
    i = data.index(b'<<') + 2
    while i < len(data):
        n = data[i]; i += 1
        nb = {}
        for v in range(1, n + 1):
            lst = []
            while data[i] != 0: lst.append(data[i]); i += 1
            i += 1; nb[v] = lst
        faces = set()
        for v, lst in nb.items():                 # clockwise list -> CCW faces (v, w_{i+1}, w_i)
            for a, b in zip(lst, lst[1:] + lst[:1]):
                f = (v, b, a); m = f.index(min(f)); faces.add(f[m:] + f[:m])
        yield [tuple(x - 1 for x in f) for f in faces]


if __name__ == '__main__':
    for n in range(4, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 11):
        k = len(all_triangulations(n))
        print(n, k, 'plantri/A000109:', A000109[n], 'OK' if k == A000109[n] else 'MISMATCH', flush=True)
