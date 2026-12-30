# fig11_final.py  version 1.2  (2026-12-30): reads figures/discovery.png and writes discovery_arxiv.png / discovery_wg.png (Figure 11 of arXiv: discovery key, relabelled)
# was: fig11_final.py  version 1.1  (2026-12-28): arc without a label inside the drawing
# was: version 1.0  (2026-12-28): Figure 11 from the original image in one go: positions from 0, keys = (position of p0, position of
# the second vertex), c0 = p'0 at the start, Y-fan (was C-fan) marked by an arc around z.  prime=True: arXiv version, prime=False: WG version
import sys, math
from PIL import Image, ImageDraw, ImageFont
import numpy as np
prime = sys.argv[1] == 'arxiv'
P = 'p′' if prime else 'p'
im = Image.open('discovery.png').convert('RGB'); A = np.array(im).astype(int); D = ImageDraw.Draw(im)
R = '/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf'
I = '/usr/share/fonts/truetype/liberation/LiberationSans-Italic.ttf'
f, fi, fs, f28 = ImageFont.truetype(R, 30), ImageFont.truetype(I, 30), ImageFont.truetype(R, 20), ImageFont.truetype(R, 28)
fi28, fs19 = ImageFont.truetype(I, 28), ImageFont.truetype(R, 19)
GREY = (196, 196, 196)
def runs(x, y, parts, center=True):
    w = sum(D.textlength(t, font=ft) for t, ft, _ in parts)
    cx = x - w / 2 if center else x
    for t, ft, dy in parts:
        D.text((cx, y + dy), t, font=ft, fill='black', anchor='ls'); cx += D.textlength(t, font=ft)
    return w
# 1. walk positions 1..15 -> 0..14 (find each old label by its text colour)
approx = {1: (495, 345), 2: (313, 302), 3: (167, 420), 4: (167, 607), 5: (313, 725), 6: (496, 683), 7: (540, 566), 8: (577, 663),
          9: (727, 726), 10: (877, 663), 11: (938, 513), 12: (877, 363), 13: (727, 301), 14: (577, 363), 15: (541, 462)}
for k, (x, y) in approx.items():
    win = A[y - 25:y + 25, x - 30:x + 30]
    ys, xs = np.where(np.all(np.abs(win - 51) <= 4, axis=2))
    cx, cy = xs.mean() + x - 30, ys.mean() + y - 25
    w = 17 * len(str(k)) + 6
    D.rectangle((cx - w / 2, cy - 15, cx + w / 2, cy + 15), fill=GREY)
    D.text((cx, cy), str(k - 1), font=f28, fill=(51, 51, 51), anchor='mm')
# 2. the start: c0 = p'0
D.rectangle((405, 300, 450, 340), fill=GREY)
parts = [('c', fi28, 0), ('0', fs19, 7), (' = ' + P, f28, 0), ('0', fs19, 7)]
w = sum(D.textlength(t, font=ft) for t, ft, _ in parts)
x1, y = 455 - w, 300
D.rounded_rectangle((x1 - 6, y - 26, x1 + w + 6, y + 12), radius=6, fill=GREY)
runs(x1, y, parts, center=False)
x0_, y0_, x1_, y1_ = 302, 156, 473, 372
pt = lambda yy: (x0_ + (x1_ - x0_) * (yy - y0_) / (y1_ - y0_), yy)
D.line([pt(312), pt(364)], fill=(140, 140, 140), width=2)
# 3. the Y-fan at z: an arc across its three pockets (named in the caption)
zx, zy, r = 540, 513, 128
D.arc((zx - r, zy - r, zx + r, zy + r), start=-62, end=62, fill=(40, 40, 40), width=3)
for a in (-62, 62):
    ax_, ay_ = zx + r * math.cos(math.radians(a)), zy + r * math.sin(math.radians(a))
    D.ellipse((ax_ - 4, ay_ - 4, ax_ + 4, ay_ + 4), fill=(40, 40, 40))
# 4. the tree side
W = 'white'
D.rectangle((1420, 90, 1980, 140), fill=W)
runs(1697, 130, [('children of T', f, 0), ('u', fs, 8), (' in discovery order', f, 0)])
D.rectangle((1330, 530, 2080, 612), fill=W)
for i, (x, kk) in enumerate(zip([1417, 1603, 1789, 1976], ['(0, 1)', '(6, 7)', '(6, 9)', '(6, 11)'])):
    runs(x, 562, [(P, f, 0), ('0', fs, 8), (' = ', f, 0), ('c', fi, 0), ('0', fs, 8)] if i == 0 else [(P, f, 0), ('0', fs, 8), (' = ', f, 0), ('z', fi, 0)])
    runs(x, 606, [('key ' + kk, f, 0)])
D.rectangle((1500, 672, 2100, 712), fill=W)
runs(1790, 706, [('a Y-fan: the same ' + P, f, 0), ('0', fs, 8)])
D.rectangle((1340, 780, 2199, 945), fill=W)
runs(1362, 815, [('key = (position of ' + P, f, 0), ('0', fs, 8), (' on the walk,', f, 0)], False)
runs(1362, 855, [('        position of the second vertex on the walk)', f, 0)], False)
runs(1362, 907, [('z occurs twice on the walk, at 6 and 14;', f, 0)], False)
runs(1362, 947, [('the right loop is sealed at the occurrence 6.', f, 0)], False)
im.save('discovery_%s.png' % sys.argv[1])
