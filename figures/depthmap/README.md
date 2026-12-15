<!-- README.md  version 1.1  (2026-12-14: data of the region examples left out to keep the repository small; only the Figure 1 graph is kept) -->
# TCT-depthmap

Large, text-free pictures (4K / 8K, 16:9) of random planar triangulations with up to about 100,000
vertices. Every face is coloured by its depth in the triangle-cycle tree (TCT): the layers of triangles,
ordered in a tree, described in *Triangle-Cycle Trees: a relational coordinate system for planar
triangulations*. You can give a graph several deep regions: parts that go deep in the tree, separated by
lighter bands. A picture of the tree itself comes with each graph.

![Four deep regions, flipped colours](examples/four_regions_flipped.jpg)

| | |
|---|---|
| ![Three deep regions](examples/three_regions_flipped.jpg) | ![Two deep regions](examples/two_regions.jpg) |
| ![Four deep regions](examples/four_regions.jpg) | ![Its TC tree](examples/four_regions_tree.jpg) |

*100,000 vertices each. The examples were made with the scripts this kit grew from, with the same method;
the kit places the lobes from the seed, so the same settings give similar, not identical, pictures. Their
graphs and layouts are not included here, to keep the repository small; the graph of the 10,000-vertex picture
is (see below).*

## Install

Python 3.10 or newer, with:

```
pip install numpy scipy matplotlib pillow
```

The window uses tkinter, which comes with the python.org installers for Windows and macOS (on Linux:
`sudo apt install python3-tk`).

## Run

**Window:** `python depthmap_ui.py`. Fill in the settings, press **Run**, and follow the log. A preview
appears when the first picture is saved. **Open folder** shows the results.

**Command line:** `python depthmap.py --help` lists all options. Examples:

```
python depthmap.py --n 100000 --regions 4 --corners 4                  # four regions, like the examples
python depthmap.py --n 100000 --regions 3 --waist sparse --sizes equal  # three regions, clean splits
python depthmap.py --n 20000 --regions 1 --root-layer --quality fast    # quick test, root layer drawn
```

## Settings

| Setting | Option | What it does |
|---|---|---|
| Vertices | `--n` | Size of the graph. 100,000 takes about 35 minutes at normal quality. |
| Deep regions | `--regions` | 1 = plain uniform random triangulation. 2 to 8 = that many lobes. |
| Region sizes | `--sizes` | `equal`, or `varied` (lobes of different sizes, so also different depths). |
| Waists | `--waist` | How full the gaps between lobes are: `sparse` (clean, early splits, straighter bands), `medium`, `full` (more organic, later splits). |
| Organic | `--organic` | Strength of the random density variation (0 = none, 0.5 = default). |
| Root layer | `--root-layer` | Draw the root's own TC too. The outline is then one face of the root (a triangle, root bottom left), the "hidden face behind". |
| Corners | `--corners` | Without root layer: the root's degree, which is the number of corners of the outline (3 to 8). The outline is a regular polygon stretched to touch all four sides of the frame; 4 gives the frame itself. |
| Separator size | `--separators` | Ideal size of the TCs that separate the deep regions (1 = off, 3 = default): thicker bands. |
| Shrink outer faces | `--shrink-outer` | Inward pull on the few big faces of TC levels 1-3 (0 = off, 40 = default), so they don't take up big pale areas. |
| Quality | `--quality` | `fast` (rough, for trying settings), `normal`, `fine`. |
| Resolution | `--res` | `4k` (3840×2160), `8k` (7680×4320) or `both`. Use 8K for 100,000 vertices. |
| Colours | `--colours` | `normal` (magma_r: light yellow = level 1, near black = deepest), `flipped` (magma: deep = light), or `both`. |
| Tree | `--no-tree` | Leave out the TC-tree picture. |
| Seed | `--seed` | Another number gives another graph and root. |

## Output (in the output folder)

- `<name>_8k.png`, `<name>_4k.png`, `<name>_flipped_8k.png`: the graph pictures.
- `<name>_tree_4k.png`: the TC tree (node size follows lining length; colours as in the graph).
- `<name>_graph.pkl`: the graph and root (faces, root, v0); with root layer also the TCT root.
- `<name>_final.pkl`: the layout (V, F, outline, anchor, X, Y), which you can render again:
  `python render_big.py <name>_graph.pkl <name>_final.pkl prefix --8k --flip`

## Redrawing the 10,000-vertex picture exactly

`data/` holds the graph (faces, root, v0) and the final layout of the original 10,000-vertex picture,
Figure 1 of the paper. It was drawn with `draw_10k.py` (root layer left out, no base edges, tree and colour
bar alongside, with its title); this redraws it pixel for pixel (checked):

```
python draw_10k.py data/original10k_final.pkl original10k.png --graph=data/original10k_graph.pkl --no-base "--title=Biggie: random triangulation, 10,000 vertices"
```

Leave out `--no-base` to draw the thin base edges as well.

`render_big.py graph.pkl final.pkl name --8k [--no-4k] [--flip]` redraws any saved graph and layout at 8K.
The graphs of the region examples above are not included (about 9 MB each).

## How it works

1. **Graph.** Convex hull of random points on a sphere, then 60·n random edge flips. For
   deep regions, the points crowd around irregularly placed lobe centres, with density
   `waist + sum of one bump per lobe`, times a smooth random field. The flips mix every neighbourhood
   but cannot fill the waists, so the TC rings around a well-placed root fall apart into one branch
   per lobe.
2. **Root.** Degree = number of corners, no edge between two non-neighbouring corners (that would cut
   the frame in two), and corners of high degree (so no corner is left nearly empty). With deep regions,
   the root is placed where the lobes are about equally near, and the candidate whose lobes keep the
   longest branches of their own in the TC tree is used.
3. **Layout** (`multilevel.py`). At this size, Tutte-type layouts collapse (face areas spread over
   10^20 and more). So the graph is coarsened by edge contractions to about 3,000 vertices and laid out
   there: re-weighted Tutte equal area, then a force relaxation (pulling edges,
   short-range push between vertices and from the opposite edge of each face). It is then refined level
   by level: each removed vertex is put back at the spot that maximises its smallest face, then relaxed
   again. The outline corners are pinned to the frame; the ideal face size is the frame area divided by
   the number of faces.
4. **Pictures** (`render_big.py`). Faces filled in their level colour, no edges, no text.

## Files

| File | Role |
|---|---|
| `depthmap_ui.py` | the window |
| `depthmap.py` | the pipeline (graph, root, layout, pictures) |
| `multilevel.py` | multilevel layout |
| `tutte_area.py`, `relax_big.py` | re-weighted Tutte equal area; force relaxation |
| `render_big.py` | pictures |
| `lobe_tree.py`, `pick_root.py`, `pick_junction.py` | measuring where the lobes part in the TC tree |
| `tct_viz.py`, `tct_rec.py`, `tct_area.py`, `gen.py`, `fpp.py` | TCT encoder and analysis, graph generator, tree drawing |
| `examples/` | the pictures shown above (reduced; the originals are 8K) |
| `data/` | graph and layout of the 10,000-vertex picture (Figure 1), to redraw it exactly |
| `draw_10k.py` | the drawing script of the original 10,000-vertex picture |

## Limits

- With few vertices, or on `fast` quality, faces are visibly stretched.
- Very sparse waists give early, clean splits but straight, thin separating bands. Full waists look
  organic but split later.
- With few corners (3) or the root layer, the outline triangle leaves white space in the frame.
- Time, normal quality: 100,000 vertices took about 35 minutes on a 2-core machine (measured). The time
  grows a little faster than the number of vertices; the window shows an estimate.
