# mesh_bench.py  version 1.0  (2026-12-13): every coder of the paper on the closed genus-0 meshes of meshes.py
"""python3 mesh_bench.py [roots=4]
Bits per vertex, same machinery as the paper's tables (Section 8.1, Appendices C.3-C.5):
  TCT     peeling coder, context mixing + location predictor   (lazy2 / model2.Model('cm'))
  EB      Edgebreaker, selected contexts + logistic regression (eb2.eb_cost(..., 'cm', lr=True))
  AD      valence coder, adaptive conquest, context mixing      (valence_baseline.VModel('cm', focus='ad'))
  Layer   BFS-layer baseline, context mixing                    (layer_baseline.LModel('cm'))
Each mesh is coded from `roots` random root darts; the table gives the mean (and the spread for TCT - EB)."""
import os, sys, random, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
import numpy as np
from meshes import mesh
from lazy2 import tct_run
from model2 import Model
from edgebreaker import clers
from eb2 import eb_cost
from valence_baseline import valence_run, VModel
from layer_baseline import layer_run, LModel


def relabel(f, r):
    """Edgebreaker's clers starts at face 0: put a face at r first so all coders start at the same root"""
    k = next(i for i, t in enumerate(f) if t[0] == r)
    return [f[k]] + f[:k] + f[k + 1:]


if __name__ == '__main__':
    roots = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    print(f'bits per vertex, mean over {roots} random root darts')
    print(f"{'mesh':9s} {'n':>6s} | {'TCT':>6s} {'EB':>6s} {'AD':>6s} {'Layer':>6s} | TCT-EB min/max   [s]")
    for name in ('blob', 'molecule', 'cadbox', 'icosphere'):
        f, n = mesh(name); rng = random.Random(7); R = {k: [] for k in ('T', 'E', 'A', 'L')}; t0 = time.time()
        for _ in range(roots):
            r, v0, _ = rng.choice(f); g = relabel(f, r)
            T = Model(mode='cm'); tct_run(T, g, r, v0); R['T'].append(T.bits() / n)
            R['E'].append(eb_cost(clers(g, 0), 'cm', lr=True).total() / n)
            A = VModel('cm', focus='ad'); valence_run(A, g, r, v0, focus='ad'); R['A'].append(A.bits() / n)
            L = LModel(mode='cm'); layer_run(L, g, r, v0); R['L'].append(L.bits() / n)
        d = np.array(R['T']) - np.array(R['E']); m = {k: np.mean(v) for k, v in R.items()}
        print(f"{name:9s} {n:6d} | {m['T']:6.3f} {m['E']:6.3f} {m['A']:6.3f} {m['L']:6.3f} | {d.min():+.3f} {d.max():+.3f}   [{time.time() - t0:.0f}]", flush=True)
