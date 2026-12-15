# mop.py  version 1.1  (2026-12-13: relative paths for the public release)
import os
# mop.py  version 1.0  (2026-11-28)
"""The relation structure M(T) of one Triangle-cycle, built from the recording encoder.

    from tct_viz import *; from mop import *
    faces, P = hull_graph(2000, seed=5); r, v0, _ = faces[0]
    info = analyse(faces, r, v0)
    t = longest_tc(info)
    M = relation_graph(info, t)
    draw_mop(M, out='mop.png')                      # occurrences on a circle, in walk order

M is a dict:
  occ    list of vertex ids, one per occurrence of the childside walk C(T), in walk order
  A      walk edges (i, i+1 mod n) between occurrence indices
  Z      pairs of occurrences of the same vertex (consecutive occurrences of each repeated vertex)
  Y      Y-chords, as occurrence index pairs
  cells  (occurrence index tuple, kind): kind 'T' terminal face (B = 0), 'P3' pocket with a lining of
         three (B = 1), 'P' pocket with a longer lining (C)
  back   backtrack edges: sealed loops of length 2 (walked out and straight back)
  X      [] -- the X-edges that complete M(T) to a MOP are NOT built here (an open question)

Occurrence indices of a sealed loop are taken from the encoder: a loop closes at a new occurrence of
its first vertex, and the recorded index is the earlier one. Check this convention against Figure 4
before building on it.
"""
import math
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def longest_tc(info):
    W = info['code']['rec']['walks']
    return max(W, key=lambda t: len(W[t]))


def relation_graph(info, t):
    R = info['code']['rec']
    occ = list(R['walks'][t]); n = len(occ)
    A = [(i, (i + 1) % n) for i in range(n)] if n >= 2 else []
    where = defaultdict(list)
    for i, v in enumerate(occ): where[v].append(i)
    Z = [(a, b) for ids in where.values() for a, b in zip(ids, ids[1:])]
    Y, cells, back = [], [], []
    for tc, loop, oc, chords, cl in R['loops']:
        if tc != t: continue
        oc = [o % n if n else 0 for o in oc]
        if len(loop) == 2:
            back.append(tuple(oc)); continue
        Y += [(oc[a], oc[b]) for a, b in chords]
        cells += [(tuple(oc[i] for i in c), kind) for c, kind in cl]
    return dict(tc=t, occ=occ, A=A, Z=Z, Y=Y, cells=cells, back=back, X=[])


def draw_mop(M, out='mop.png', size=8, labels=True, dpi=200):
    """Occurrences on a circle in walk order: A thick, Y thin, Z double, backtrack edges dotted,
    B=1 written in triangular pocket cells, C written in larger pocket cells."""
    n = len(M['occ'])
    pos = {i: (math.cos(2 * math.pi * i / n + math.pi / 2), math.sin(2 * math.pi * i / n + math.pi / 2)) for i in range(n)}
    fig, ax = plt.subplots(figsize=(size, size))
    def seg(a, b, **kw):
        ax.plot([pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]], **kw)
    for a, b in M['A']: seg(a, b, color='k', lw=2.4, zorder=2)
    for a, b in M['Y']: seg(a, b, color='k', lw=0.7, zorder=1)
    for a, b in M['Z']:
        seg(a, b, color='k', lw=4, zorder=1); seg(a, b, color='w', lw=1.6, zorder=1)
    for a, b in M['back']: seg(a, b, color='0.4', lw=1, ls=':', zorder=1)
    for c, kind in M['cells']:
        if kind == 'T': continue
        x = sum(pos[i][0] for i in c) / len(c); y = sum(pos[i][1] for i in c) / len(c)
        ax.text(x, y, 'B=1' if kind == 'P3' else 'C', ha='center', va='center', fontsize=8,
                fontweight='bold', fontstyle='italic')
    if labels and n <= 80:
        for i, v in enumerate(M['occ']):
            ax.text(pos[i][0] * 1.07, pos[i][1] * 1.07, str(v), ha='center', va='center', fontsize=7)
    ax.scatter([p[0] for p in pos.values()], [p[1] for p in pos.values()], s=12, c='w', edgecolors='k', zorder=3)
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_title(f"M(T) of TC {M['tc']}: {n} occurrences, {len(M['Y'])} Y, {len(M['Z'])} Z, "
                 f"{sum(1 for c in M['cells'] if c[1] != 'T')} pockets", fontsize=9)
    fig.savefig(out, dpi=dpi, bbox_inches='tight'); plt.close(fig)
    return out
