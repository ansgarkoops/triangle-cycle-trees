"""Benchmark graphs exactly as generated in compare_eb.py (cached in /tmp for speed)."""
import os, pickle, random, numpy as np
from gen import sphere_hull, flip_mix, stacked

KINDS = ('uniform', 'hull', 'stacked')


def bench_graph(kind, n, cache=True):
    """returns (faces, r, v0) -- identical to compare_eb.py / measure_lazy.py"""
    fn = f'/tmp/tct_graph_{kind}_{n}.pkl'
    if cache and os.path.exists(fn):
        with open(fn, 'rb') as fh: return pickle.load(fh)
    rng = random.Random(n); nr_ = np.random.default_rng(n)
    f = sphere_hull(n, nr_)
    if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
    if kind == 'stacked': f = stacked(n, rng)
    r, v0, _ = rng.choice(f)
    out = (f, r, v0)
    if cache:
        with open(fn, 'wb') as fh: pickle.dump(out, fh)
    return out


def tune_graph(kind, n, seed):
    """independent graphs (different seed) used for choosing contexts -- NOT the benchmark graphs"""
    fn = f'/tmp/tct_tune_{kind}_{n}_{seed}.pkl'
    if os.path.exists(fn):
        with open(fn, 'rb') as fh: return pickle.load(fh)
    rng = random.Random(seed); nr_ = np.random.default_rng(seed)
    f = sphere_hull(n, nr_)
    if kind == 'uniform': f = flip_mix(f, 60 * n, rng)
    if kind == 'stacked': f = stacked(n, rng)
    r, v0, _ = rng.choice(f)
    out = (f, r, v0)
    with open(fn, 'wb') as fh: pickle.dump(out, fh)
    return out
