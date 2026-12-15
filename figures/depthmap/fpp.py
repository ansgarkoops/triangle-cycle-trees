# fpp.py  version 1  (2026-11-26)
"""de Fraysseix-Pach-Pollack straight-line grid drawing of a triangulation of the sphere.
Every vertex gets integer coordinates in a (2n-4) x (n-2) grid, so faces never get crushed,
however deep the graph is. Outer face (v1, v2, vn) with v1 = (0, 0), v2 = (2n-4, 0)."""
from collections import defaultdict


def canonical_order(faces, v1, v2):
    """canonical ordering v1, v2, v3, ..., vn with (v1, v2, vn) a face; found by peeling
    vertices off the outer contour from vn down (a contour vertex may go if it has no chord)."""
    T = {}
    for a, b, c in faces:
        T[(a, b)] = c; T[(b, c)] = a; T[(c, a)] = b
    rot = defaultdict(dict)                          # rot[u][v] = next neighbour after v around u
    for (u, v), w in T.items(): rot[u][v] = w
    nb = {u: set(d) for u, d in rot.items()}
    vn = T[(v2, v1)]                                 # face (v2, v1, vn) on the other side of v1v2
    if (v1, v2) in T and T[(v1, v2)] == vn: pass
    removed = set()
    contour = [v1, vn, v2]
    order = []
    n = len(nb)
    while len(contour) > 2:
        cset = {v: i for i, v in enumerate(contour)}
        pick = None
        for i in range(1, len(contour) - 1):
            w = contour[i]
            if all(u not in cset or abs(cset[u] - i) == 1 for u in nb[w] if u not in removed):
                pick = i; break
        assert pick is not None, 'no chord-free contour vertex (not a triangulation?)'
        w = contour[pick]; a, b = contour[pick - 1], contour[pick + 1]
        # neighbours of w still present, from a to b, avoiding removed ones
        def arc(step):
            path, u = [a], a
            while u != b:
                u = step(u)
                if u in removed: return None
                path.append(u)
            return path
        p = arc(lambda u: rot[w][u])
        if p is None:
            inv = {x: y for y, x in rot[w].items()}
            p = arc(lambda u: inv[u])
        order.append(w); removed.add(w)
        contour = contour[:pick] + p[1:-1] + contour[pick + 1:]
        if len(contour) == 3 and len(removed) == n - 3 and False: break
    order.append(contour[1]) if len(contour) > 2 else None
    rest = [v for v in nb if v not in removed and v not in (v1, v2)]
    seq = [v1, v2] + rest + order[::-1]
    assert len(seq) == n and len(set(seq)) == n
    return seq, nb


def fpp(faces, v1, v2):
    seq, nb = canonical_order(faces, v1, v2)
    n = len(seq)
    x, y = {}, {}
    under = {}
    a, b, c = seq[0], seq[1], seq[2]
    x[a], y[a] = 0, 0; x[b], y[b] = 2, 0; x[c], y[c] = 1, 1
    under = {a: [a], b: [b], c: [c]}
    contour = [a, c, b]
    placed = {a, b, c}
    for vk in seq[3:]:
        idx = [i for i, w in enumerate(contour) if w in nb[vk]]
        p, q = min(idx), max(idx)
        for w in contour[p + 1:q]:
            for u in under[w]: x[u] += 1
        for w in contour[q:]:
            for u in under[w]: x[u] += 2
        wp, wq = contour[p], contour[q]
        x[vk] = (x[wp] - y[wp] + x[wq] + y[wq]) // 2
        y[vk] = (x[wq] + y[wq] - x[wp] + y[wp]) // 2
        under[vk] = [vk] + [u for w in contour[p + 1:q] for u in under[w]]
        contour = contour[:p + 1] + [vk] + contour[q:]
        placed.add(vk)
    return {v: (x[v], y[v]) for v in seq}, seq
