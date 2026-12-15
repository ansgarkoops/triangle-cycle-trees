# analyse_random.py  version 1.1  (2026-11-29)
"""Merge rand_N_*.json, print mean/sd/skew/excess kurtosis per variable and n, and plot:
depth / n^(1/4) at each n (shape check), and all variables at n = 255."""
import json, glob
from collections import Counter
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
KEYS = ['depth', 'width', 'leaves', 'X', 'Y', 'Z', 'A', 'B', 'C']
NAMES = {'depth': 'Maximum TCT depth', 'width': 'Maximum TCT width', 'leaves': 'TCT leaves',
         'X': 'X-relations', 'Y': 'Y-relations', 'Z': 'Z-relations',
         'A': 'A (walk edges)', 'B': 'B (bubble bit 1)', 'C': 'C (larger pockets)'}
H = {}
for fn in glob.glob('rand_*.json'):
    d = json.load(open(fn)); n = d['n']
    for k in KEYS:
        H.setdefault(n, {}).setdefault(k, Counter()).update({int(a): b for a, b in d['hist'][k].items()})
def mom(h):
    N = sum(h.values()); m = sum(a * b for a, b in h.items()) / N
    v = sum(b * (a - m) ** 2 for a, b in h.items()) / N
    s = sum(b * (a - m) ** 3 for a, b in h.items()) / N / v ** 1.5
    ku = sum(b * (a - m) ** 4 for a, b in h.items()) / N / v ** 2 - 3
    return N, m, v ** .5, s, ku
rows = []
for n in sorted(H):
    for k in KEYS:
        N, m, sd, s, ku = mom(H[n][k]); rows.append((n, k, N, m, sd, s, ku))
        print(f'n={n:5d} {k:7s} N={N:6d} mean={m:9.2f} sd={sd:7.2f} skew={s:6.2f} exkurt={ku:6.2f}')
json.dump(rows, open('moments.json', 'w'))
# figure 1: depth shape at each n
fig, axs = plt.subplots(1, len(H), figsize=(4.3 * len(H), 3.6), sharey=False)
for ax, n in zip(axs, sorted(H)):
    h = H[n]['depth']; N = sum(h.values()); xs = sorted(h)
    ax.bar(xs, [h[x] / N for x in xs], width=0.8, color='#257de0', edgecolor='white')
    _, m, sd, s, _ = mom(h)
    ax.set_title(f'n = {n:,}   ({N:,} graphs)', loc='left', fontsize=11)
    ax.text(0.98, 0.95, f'mean {m:.1f}\nsd {sd:.2f}\nskew {s:.2f}', transform=ax.transAxes, ha='right', va='top', fontsize=9, color='#333')
    ax.set_xlabel('maximum TCT depth'); 
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    ax.grid(axis='y', color='#e6e6e6'); ax.set_axisbelow(True)
axs[0].set_ylabel('share of graphs')
fig.suptitle('Maximum TCT depth of near-uniform random triangulations', x=0.01, ha='left', fontsize=13)
fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig('depth_by_n.png', dpi=150)
# figure 2: all variables at the largest n with many samples (255)
n0 = 255
fig, axs = plt.subplots(3, 3, figsize=(13, 10))
for ax, k in zip(axs.flat, KEYS):
    h = H[n0][k]; xs = sorted(h)
    ax.bar(xs, [h[x] for x in xs], width=0.85 if len(xs) < 40 else 1.0, color='#257de0', edgecolor='white' if len(xs) < 40 else '#257de0', linewidth=0.6)
    _, m, sd, s, _ = mom(h)
    ax.set_title(NAMES[k], loc='left', fontsize=12)
    ax.text(0.98, 0.95, f'mean {m:.1f}\nsd {sd:.1f}\nskew {s:.2f}', transform=ax.transAxes, ha='right', va='top', fontsize=9, color='#333')
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    ax.grid(axis='y', color='#e6e6e6'); ax.set_axisbelow(True)
for ax in axs[:, 0]: ax.set_ylabel('graphs')
fig.suptitle(f'10,000 random triangulations with n = {n0} (sphere hull + 60n random flips), one random root each', x=0.01, ha='left', fontsize=14)
fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig('hist_n255.png', dpi=150)
