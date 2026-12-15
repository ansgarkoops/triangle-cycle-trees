# plot_cost100.py  version 1.1  (2026-11-29)
"""Histogram of TCT and Edgebreaker cost on 20,000 exactly uniform triangulations with n = 100,
plus hill-climb results and the structured families. Writes cost100.png."""
import json, glob
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
R = [json.loads(l) for fn in sorted(glob.glob('cost100_*.jsonl')) for l in open(fn)]
t = np.array([r['tct'] for r in R]); e = np.array([r['eb'] for r in R])
cl = {fn: json.load(open(fn))['traj'][-1] for fn in sorted(glob.glob('climb_*.json'))}
fam = json.load(open('families100.json'))
BLUE, ORANGE, INK, MUTED = '#257de0', '#f47230', '#191919', '#666666'
fig = plt.figure(figsize=(14, 6))
ax = fig.add_axes([0.05, 0.12, 0.55, 0.72]); bx = fig.add_axes([0.72, 0.12, 0.26, 0.72])
bins = np.arange(3.1, 4.0, 0.01)
ax.hist(t, bins=bins, color=BLUE, alpha=0.85, label=f'TCT peeling coder (mean {t.mean():.2f})', edgecolor='white', linewidth=0.4)
ax.hist(e, bins=bins, color=ORANGE, alpha=0.75, label=f'Edgebreaker, same engine (mean {e.mean():.2f})', edgecolor='white', linewidth=0.4)
ax.axvline(np.log2(256 / 27), color=INK, lw=1.2, ls=(0, (4, 3)))
ax.set_ylim(0, 1500)
ax.text(np.log2(256 / 27) - 0.006, 1470, 'optimum\nlog₂(256/27)', ha='right', va='top', fontsize=9, color=INK)
for k, v in cl.items():
    ax.plot([v], [8], marker='v', ms=9, color=INK)
mx = [v for k, v in cl.items() if 'max' in k]; mn = [v for k, v in cl.items() if 'min' in k]
ax.annotate('TCT after hill-climbing\nflips towards higher cost', xy=(np.mean(mx), 12), xytext=(3.7, 300), fontsize=9, color=INK,
            arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.8))
ax.set_xlim(3.1, 3.97)
ax.set_xlabel('bits per vertex'); ax.set_ylabel('graphs')
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.grid(axis='y', color='#e6e6e6'); ax.set_axisbelow(True)
ax.legend(frameon=False, loc='upper right', fontsize=9.5, ncol=2)
ax.set_title('20,000 exactly uniform triangulations, n = 100, random root', loc='left', fontsize=12)
rows = [('deep (nested triangles)', fam['deep']), ('bushy (n = 99)', fam['bushy (n = 99)']), ('flat', fam['flat']),
        ('Delaunay-like', fam['Delaunay-like']), ('stacked', fam['stacked']), ('uniform (mean)', [t.mean()]),
        ('cheapest found by flips', mn), ('dearest found by flips', mx)]
for i, (name, v) in enumerate(rows):
    y = len(rows) - 1 - i
    bx.plot([min(v), max(v)], [y, y], color=BLUE, lw=2, solid_capstyle='round')
    bx.plot([np.mean(v)], [y], 'o', color=BLUE, ms=7)
    bx.text(np.mean(v) + 0.08, y + 0.18, f'{np.mean(v):.2f}', fontsize=9, color=INK)
bx.set_yticks(range(len(rows))); bx.set_yticklabels([r[0] for r in rows][::-1], fontsize=9.5)
bx.set_xlim(0, 4.3); bx.set_xlabel('TCT bits per vertex, n = 100')
for s in ('top', 'right'): bx.spines[s].set_visible(False)
bx.grid(axis='x', color='#e6e6e6'); bx.set_axisbelow(True)
bx.set_title('Families (dot: mean; line: range)', loc='left', fontsize=12)
fig.savefig('cost100.png', dpi=150)
