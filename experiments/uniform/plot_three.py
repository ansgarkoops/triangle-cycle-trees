# plot_three.py  version 1.0  (2026-11-29)
"""three_graphs.json -> three_graphs_allroots.png (one panel per variable, one step line per graph)
and three_graphs_allroots.xlsx (one row per graph and root)."""
import json
from collections import Counter
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from openpyxl import Workbook
from openpyxl.styles import Font
KEYS = ['depth', 'width', 'leaves', 'X', 'Y', 'Z', 'A', 'B', 'C']
NAMES = {'depth': 'Maximum TCT depth', 'width': 'Maximum TCT width', 'leaves': 'TCT leaves',
         'X': 'X-relations', 'Y': 'Y-relations', 'Z': 'Z-relations',
         'A': 'A (walk edges)', 'B': 'B (bubble bit 1)', 'C': 'C (larger pockets)'}
COL = {10: '#257de0', 20: '#f47230', 30: '#00b894'}
D = {int(k): v for k, v in json.load(open('three_graphs.json')).items()}
fig, axs = plt.subplots(3, 3, figsize=(13, 10))
for ax, k in zip(axs.flat, KEYS):
    for L in (10, 20, 30):
        h = Counter(r[k] for r in D[L]['rows']); lo, hi = min(h), max(h)
        xs = list(range(lo - 1, hi + 2)); ys = [h.get(x, 0) for x in xs]
        ax.step(xs, ys, where='mid', color=COL[L], lw=2, label=f'graph with {L} leaves at its sample root')
    ax.set_title(NAMES[k], loc='left', fontsize=12)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    ax.grid(axis='y', color='#e6e6e6'); ax.set_axisbelow(True)
for ax in axs[:, 0]: ax.set_ylabel('roots (of 255)')
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc='upper right', ncol=3, frameon=False, fontsize=10, bbox_to_anchor=(0.99, 0.955))
fig.suptitle('Three random triangulations with n = 255 (sphere hull + 60n flips), every vertex as root', x=0.01, ha='left', fontsize=14)
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig('three_graphs_allroots.png', dpi=150)
wb = Workbook(); ws = wb.active; ws.title = 'All roots'
head = ['Graph (leaves at sample root)', 'Seed', 'Root vertex'] + [NAMES[k] for k in KEYS]
ws.append(head)
for c in ws[1]: c.font = Font(bold=True)
for L in (10, 20, 30):
    for r in D[L]['rows']: ws.append([L, D[L]['seed'], r['root']] + [r[k] for k in KEYS])
ws.freeze_panes = 'A2'; ws.auto_filter.ref = ws.dimensions
for i, w in enumerate([28, 8, 11] + [18] * 9, 1): ws.column_dimensions[chr(64 + i)].width = w
wb.save('three_graphs_allroots.xlsx')
for L in (10, 20, 30):
    rs = D[L]['rows']
    print(L, {k: (min(r[k] for r in rs), round(sum(r[k] for r in rs) / len(rs), 1), max(r[k] for r in rs)) for k in KEYS})
