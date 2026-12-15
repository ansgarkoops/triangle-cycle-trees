"""Edgebreaker (Rossignac 1999) on a corner table, for closed genus-0 triangulations.
Produces the CLERS string; used as the baseline coder."""


def corner_table(faces):
    V = [v for f in faces for v in f]
    opp = {}
    for c in range(len(V)):
        t, i = divmod(c, 3)
        a, b = V[3 * t + (i + 1) % 3], V[3 * t + (i + 2) % 3]
        opp[(a, b)] = c
    O = [0] * len(V)
    for c in range(len(V)):
        t, i = divmod(c, 3)
        a, b = V[3 * t + (i + 1) % 3], V[3 * t + (i + 2) % 3]
        O[c] = opp[(b, a)]
    return V, O


def clers(faces, start=0):
    V, O = corner_table(faces)
    n_ = lambda c: 3 * (c // 3) + (c % 3 + 1) % 3
    p_ = lambda c: 3 * (c // 3) + (c % 3 + 2) % 3
    r_ = lambda c: O[n_(c)]
    l_ = lambda c: O[p_(c)]
    M = set(); U = set(); out = []
    c = 3 * start
    M |= {V[c], V[n_(c)], V[p_(c)]}; U.add(c // 3)
    stack = [O[c]]
    while stack:
        c = stack.pop()
        while True:
            U.add(c // 3)
            if V[c] not in M:
                out.append('C'); M.add(V[c]); c = r_(c)
            elif r_(c) // 3 in U:
                if l_(c) // 3 in U: out.append('E'); break
                out.append('R'); c = l_(c)
            elif l_(c) // 3 in U:
                out.append('L'); c = r_(c)
            else:
                out.append('S'); stack.append(l_(c)); c = r_(c)
    assert len(U) == len(faces) and len(M) == len({v for f in faces for v in f})
    return out
