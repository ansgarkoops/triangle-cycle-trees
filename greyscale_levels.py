# greyscale_levels.py  version 1.1  (2026-12-30): optional crop of the top rows (the title); 1.0: level colours to greys (Figure 19 of arXiv)
"""Recolour a level-coloured figure to greys: each fill colour gets its own grey (light = level 1),
anti-aliased pixels are unmixed against black, white and grey line colours and re-mixed with the new grey.
Usage: python3 greyscale_levels.py in.png out.png [crop_top]
crop_top: number of pixel rows cut off the top (135 removes the title of extremes_n15.png)."""
import sys
import numpy as np
from PIL import Image

FILLS = {(254, 198, 138): 238, (244, 103, 92): 205, (173, 52, 124): 165, (92, 22, 127): 120}
OTHERS = [(255, 255, 255), (17, 17, 17), (0, 0, 0), (153, 153, 153), (85, 85, 85), (51, 51, 51)]

im = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(float)
H, W, _ = im.shape
p = im.reshape(-1, 3)
grey = p @ np.array([0.299, 0.587, 0.114])           # default: plain luminance (neutral pixels unchanged)
best = np.full(len(p), np.inf)
out = grey.copy()
sat = p.max(1) - p.min(1)
coloured = sat > 12
cand = []
fills = list(FILLS.items())
for F, g in fills:
    F = np.array(F, float)
    for Q in [np.array(q, float) for q in OTHERS] + [np.array(f, float) for f, _ in fills if f != tuple(F)]:
        d = F - Q
        a = np.clip(((p - Q) @ d) / (d @ d), 0, 1)
        res = np.linalg.norm(p - (Q + a[:, None] * d), axis=1)
        qg = FILLS.get(tuple(int(x) for x in Q), float(Q @ np.array([0.299, 0.587, 0.114])))
        val = a * g + (1 - a) * qg
        upd = coloured & (res < best)
        best[upd] = res[upd]; out[upd] = val[upd]
img = Image.fromarray(np.clip(out, 0, 255).reshape(H, W).astype(np.uint8), 'L')
top = int(sys.argv[3]) if len(sys.argv) > 3 else 0
img.crop((0, top, W, H)).save(sys.argv[2])
print('max residual on coloured pixels:', round(float(best[coloured].max()), 1), 'coloured px:', int(coloured.sum()))
