# stats_core.py  version 1.0  (2026-12-19): the measuring function of stats.py 1.0, importable, returning a summary row
"""Usage: python3 stats.py n [res mod]   (res/mod split plantri's output into parts)
Weights:  A = every rooted map (graph + root dart + orientation, up to symmetry) counts 1;
          B = every graph (plantri, mirror images identified) counts 1, split equally over its n vertices
              (one dart per vertex; the TC tree does not depend on the dart).
Writes stats_<n>[_<res>].json : {weighting: {variable: {value: weight}}}."""
import sys, subprocess, io, json
from collections import Counter, defaultdict
from enum_tri import read_planar_code
from seqs import rotations, canon
from tct_mop import encode



def measure(faces, rot, r, v0, w, h):
    code = encode(faces, r, v0)
    rec, depth = code['tcrec'], code['depth']
    nb = {v: set(rot[v]) for v in rot}
    ecc = max(depth.values())
    # per rooted map
    row = {'root degree': len(rot[r]), 'height': ecc, 'total distance': sum(depth.values()), 'TCs': len(rec),
           'leaf TCs': sum(1 for t in rec if t[2] == 0), 'terminal faces': code['stats']['terminal']}
    h['root degree'][len(rot[r])] += w
    h['height (eccentricity of root)'][ecc] += w
    h['total distance from root'][sum(depth.values())] += w
    h['number of TCs'][len(rec)] += w
    h['leaf TCs'][sum(1 for t in rec if t[2] == 0)] += w
    h['children of root TC'][rec[0][2]] += w
    intro = [rec[0][1]] + [t[3] for t in rec[1:]]
    h['largest TC (vertices introduced)'][max(intro)] += w
    lev = Counter(depth.values())
    h['widest level (vertices)'][max(c for k, c in lev.items() if k > 0)] += w
    h['eager code length (symbols)'][len(code['syms']) + len(code['parens']) + len(code['cells'])] += w
    h['terminal faces'][code['stats']['terminal']] += w
    h['0-faces'][sum(t[0] for t in rec[1:])] += w
    h['1-faces'][rec[0][1] + sum(t[1].count('1') for t in rec[1:])] += w
    # per level
    tcs_at = Counter(t[6] for t in rec)
    for k in range(1, ecc + 1):
        h['vertices at depth %d' % k][lev[k]] += w
        h['TCs at depth %d' % k][tcs_at[k]] += w
    # per TC
    for t in rec:
        mop = t[4]
        seals = [x for x in mop if x[0] == 'seal']
        cells = [c for x in seals for c in x[3]]
        h['TC: depth'][t[6]] += w
        h['TC: children'][t[2]] += w
        h['TC: Y-chords'][sum(len(x[2]) for x in seals)] += w
        h['TC: B cells, pocket'][cells.count('B')] += w
        h['TC: B cells, terminal face'][cells.count('T')] += w
        h['TC: C cells (pocket, lining > 3)'][sum(1 for c in cells if c[0] == 'C')] += w
        if t[0] == 'root':
            h['TC: vertices introduced'][t[1]] += w
            continue
        l, word, ch, ni = t[0], t[1], t[2], t[3]
        m = word.count('1')
        steps = [x for x in mop if x == 'N' or x[0] == 'R']
        h['TC: lining length (zeros)'][l] += w
        h['TC: walk length (ones = A relations)'][m] += w
        h['TC: word length'][l + m] += w
        h['TC: vertices introduced'][ni] += w
        h['TC: Z returns'][sum(1 for x in steps if x != 'N')] += w
        h['TC: backtrack edges'][sum(1 for a, b in zip(steps, steps[1:]) if a == 'N' and b == ('R', 1))] += w
        h['TC: is a wheel'][int(m == 0)] += w
        if ni >= 3: h['TC: at children bound (k-2)'][int(ch == ni - 2)] += w
    # per vertex
    inlin = Counter(v for t in rec[1:] for v in t[5])
    for v, d in depth.items():
        h['vertex: degree'][len(rot[v])] += w
        h['vertex: depth'][d] += w
        h['vertex: TCs containing it'][1 + inlin[v]] += w
        if v != r: h['vertex: is a dead end'][int(all(depth[u] < d for u in nb[v]))] += w
    row['dead ends'] = sum(1 for v, d in depth.items() if v != r and all(depth[u] < d for u in nb[v]))
    return row
