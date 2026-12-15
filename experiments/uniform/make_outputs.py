# make_outputs.py  version 1.0  (2026-11-29)
"""pergraph_12.csv + exh_12.json -> tct_n12_counts.xlsx and tct_n12_histograms.png"""
import csv, json
from collections import Counter
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from openpyxl import Workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter
KEYS = ['depth', 'width', 'leaves', 'X', 'Y', 'Z', 'A', 'B', 'C']
NAMES = {'depth': 'Maximum TCT depth', 'width': 'Maximum TCT width', 'leaves': 'TCT leaves',
         'X': 'X-relations', 'Y': 'Y-relations', 'Z': 'Z-relations',
         'A': 'A (walk edges)', 'B': 'B (bubble bit 1)', 'C': 'C (larger pockets)'}
rows = list(csv.DictReader(open('pergraph_12.csv')))
allr = json.load(open('exh_12.json'))
wb = Workbook(); ws = wb.active; ws.title = 'Per graph'
head = ['Graph (plantri order)', 'n', 'Root vertex', 'Root neighbour v0', 'Root degree'] + [NAMES[k] for k in KEYS]
ws.append(head)
for r in rows:
    ws.append([int(r['graph']), int(r['n']), int(r['root']), int(r['v0']), int(r['root degree'])] + [int(r[k]) for k in KEYS])
for i in range(1, len(head) + 1):
    ws.cell(1, i).font = Font(bold=True); ws.column_dimensions[get_column_letter(i)].width = max(12, len(head[i-1]) + 2)
ws.freeze_panes = 'A2'; ws.auto_filter.ref = ws.dimensions
hs = wb.create_sheet('Histograms')
hs.append(['Variable', 'Value', 'Graphs (one root each)', 'Rooted runs (every dart, both orientations)'])
for c in hs[1]: c.font = Font(bold=True)
for k in KEYS:
    g = Counter(int(r[k]) for r in rows); a = {int(v): c for v, c in allr['hist'][k].items()}
    for v in sorted(set(g) | set(a)):
        hs.append([NAMES[k], v, g.get(v, 0), a.get(v, 0)])
for i, w in enumerate([22, 8, 24, 42], 1): hs.column_dimensions[get_column_letter(i)].width = w
nt = wb.create_sheet('Notes')
for line in [
    'n = 12: all 7,595 triangulations from plantri 5.8 (mirror images identified).',
    'Per graph sheet: rooted at the lowest-numbered vertex and its lowest-numbered neighbour.',
    'Rooted-runs column: every directed edge of every graph and of its mirror image (911,400 runs).',
    'Depth: number of TC levels (T0 = 1). Width: most TCs on one level. Leaves: TCs with no child pocket.',
    'X, Y, Z, A, B, C are summed over all TCs. Y = Y-chords; Z = consecutive occurrences of one vertex on a childside walk;',
    'A = walk edges; X = remaining MOP diagonals, (k - 3) - Y - Z per walk of k occurrences;',
    'B = triangular cells with bubble bit 1; C = pockets with lining longer than 3. Check: B + C = #TCs - 1.']:
    nt.append([line])
nt.column_dimensions['A'].width = 120
wb.save('tct_n12_counts.xlsx')

fig, axs = plt.subplots(3, 3, figsize=(13, 10))
for ax, k in zip(axs.flat, KEYS):
    g = Counter(int(r[k]) for r in rows); xs = sorted(g)
    ax.bar(xs, [g[x] for x in xs], width=0.8, color='#257de0', edgecolor='white', linewidth=1)
    ax.set_title(NAMES[k], fontsize=12, loc='left')
    ax.set_xticks(xs if len(xs) <= 14 else xs[::2])
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.spines['left'].set_color('#999'); ax.spines['bottom'].set_color('#999')
    ax.tick_params(colors='#444', labelsize=9); ax.grid(axis='y', color='#e6e6e6'); ax.set_axisbelow(True)
for ax in axs[:, 0]: ax.set_ylabel('graphs', color='#444')
fig.suptitle('All 7,595 triangulations with n = 12 (plantri), one root each', fontsize=14, x=0.02, ha='left')
fig.tight_layout(rect=(0, 0, 1, 0.96)); fig.savefig('tct_n12_histograms.png', dpi=150)
for k in KEYS:
    g = Counter(int(r[k]) for r in rows); print(k, dict(sorted(g.items())))
