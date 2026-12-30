# fig12_relabel.py  version 1.2  (2026-12-30): reads figures/lemma4.png and writes lemma4_labelled.png (Figure 12 of arXiv)
# was: fig12_relabel.py  version 1.1  (2026-12-28): exact cover boxes and font sizes; Figure 12 (Lemma 4): calligraphic P, K, Q1, Q2 redrawn in LaTeX \mathcal style to match the text
import io
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from PIL import Image
plt.rcParams['font.family'] = 'Liberation Sans'
plt.rcParams['mathtext.fontset'] = 'cm'
im = Image.open('lemma4.png').convert('RGB')
A = np.array(im)

def render(s, size, weight='normal', halo=True):
    fig = plt.figure(figsize=(0.01, 0.01), dpi=100)
    t = fig.text(0, 0, s, fontsize=size, fontweight=weight, color='black')
    if halo:
        t.set_path_effects([pe.withStroke(linewidth=size * 0.35, foreground='white')])
    buf = io.BytesIO()
    fig.savefig(buf, dpi=100, transparent=True, bbox_inches='tight', pad_inches=0.04)
    plt.close(fig)
    return Image.open(buf).convert('RGBA')

def cover(box, colour=None):
    x0, y0, x1, y1 = box
    if colour is None:
        colour = tuple(int(v) for v in A[y0 - 2, x0 - 2])
    im.paste(colour, box)

def paste(s, cx, cy, size, **kw):
    t = render(s, size, **kw)
    im.paste(t, (int(cx - t.width / 2), int(cy - t.height / 2)), t)

# labels inside the drawings (old ones: curly script with a white halo)
cover((252, 227, 310, 274), (220, 220, 220)); paste(r'$\mathcal{P}$', 281, 250, 30)
cover((718, 232, 780, 274), (220, 220, 220)); paste(r'$\mathcal{K}$', 748, 253, 28)
cover((882, 232, 944, 274), (220, 220, 220)); paste(r'$\mathcal{K}$', 912, 253, 28)
cover((1230, 236, 1320, 296), (220, 220, 220)); paste(r'$\mathcal{Q}_1$', 1267, 264, 28)
cover((1444, 240, 1512, 298), (220, 220, 220)); paste(r'$\mathcal{Q}_2$', 1477, 268, 28)
# panel subtitles (a) and (b), redrawn whole
cover((60, 530, 570, 612), (255, 255, 255))
paste(r'(a) A pocket $\mathcal{P}$', 277, 553, 24, weight='bold', halo=False)
paste(r'its lining $\partial\mathcal{P}$ and inside it W', 275, 593, 19.5, halo=False)
cover((580, 576, 1090, 612), (255, 255, 255))
paste(r"faces F$'$ (grey) up to C(T$'$); $\mathcal{K}$ is beyond", 835, 593, 19.5, halo=False)
im.save('lemma4_labelled.png')
