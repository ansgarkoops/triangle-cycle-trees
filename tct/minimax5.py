"""Minimax design of a FIXED probability code for lazy4 (offset-free chords, H merged).

cost(log; theta) = sum over decisions of [-theta_sym + logsumexp(theta_opts)] / ln 2
                   + pop terms (geometric over 1..b with ratio rho) + root header.
For a fixed set of (graph, root) logs the worst case is a max of convex functions of theta,
so we alternate: adversary finds bad graphs for the current code -> re-optimise theta."""
import math, random, time, sys
from collections import Counter
import numpy as np
from scipy.optimize import minimize
from lazy5 import encode5 as encode4
from tct import third_map
from gen import sphere_hull, flip_mix, stacked, nested_triangles
from adversary import flip
from families import cone
from enum_tri import all_triangulations
from test_all import mirror

SYMS = ['N', 'L', 'H', 'J', 'R', 'I', 'T', 'E']
IDX = {s: i for i, s in enumerate(SYMS)}


def features(log):
    dec = Counter(); pops = []; head = 0.0
    for e in log:
        if e[0] == 'root': head += 2 * int(math.log2(e[1])) + 1; continue
        opts, sym = e[1], e[-1]
        dec[(tuple(sorted(IDX[o] for o in opts)), IDX[sym[0]])] += 1
        if sym[0] == 'P' and e[2] > 1: pops.append((e[2], sym[1]))
    return dec, pops, head


def cost_f(F, theta, lrho):
    dec, pops, head = F
    bits = head
    for (opts, s), m in dec.items():
        o = theta[list(opts)]; mx = o.max()
        bits += m * (-(theta[s]) + mx + math.log(np.exp(o - mx).sum())) / math.log(2)
    rho = 1 / (1 + math.exp(-lrho))
    for b, q in pops:
        bits -= math.log2((1 - rho) * rho ** (q - 1) / (1 - rho ** b))
    return bits


def optimise(Fs, ns, x0):
    """minimise max_i cost_i/n_i (smoothed max, then refined)"""
    def obj(x, beta):
        th, lr = x[:-1], x[-1]
        v = np.array([cost_f(F, th, lr) / n for F, n in zip(Fs, ns)])
        m = v.max(); return m + math.log(np.exp(beta * (v - m)).sum()) / beta
    x = np.array(x0, float)
    for beta in (20, 80, 400):
        x = minimize(obj, x, args=(beta,), method='Nelder-Mead',
                     options=dict(maxiter=4000, xatol=1e-4, fatol=1e-6)).x
    th, lr = x[:-1], x[-1]
    return x, max(cost_f(F, th, lr) / n for F, n in zip(Fs, ns))


def worst_dart(faces, theta, lr):
    best = (-1, None)
    for d in third_map(faces):
        F = features(encode4(faces, *d)['log']); c = cost_f(F, theta, lr)
        if c > best[0]: best = (c, F)
    return best


def climb(faces, theta, lr, steps, rng, ndarts=3, temp=0.5):
    darts = rng.sample(list(third_map(faces)), ndarts)
    sc = lambda Fc, D: max(cost_f(features(encode4(Fc, *d)['log']), theta, lr) for d in D)
    cur = sc(faces, darts); best = (cur, faces)
    for _ in range(steps):
        f = rng.choice(faces); i = rng.randrange(3); g = flip(faces, f[i], f[(i + 1) % 3])
        if g is None: continue
        T = third_map(g); dl = [d for d in darts if d in T] or rng.sample(list(T), ndarts)
        s = sc(g, dl)
        if s >= cur or rng.random() < math.exp((s - cur) / temp):
            faces, cur, darts = g, s, dl
            if cur > best[0]: best = (cur, faces)
    return best[1]


if __name__ == '__main__':
    rng = random.Random(3); nr = np.random.default_rng(3)
    # start: Edgebreaker-like probabilities  N 1/2, L H J P 1/8 each; I 1/2, T E 1/4; rho 1/2
    p = dict(N=.5, L=.125, H=.125, J=.125, R=.125, I=.5, T=.25, E=.25)
    x = np.array([math.log(p[s]) for s in SYMS] + [0.0])
    pool = []                                      # (features, n)
    def add(faces):
        n = len({v for f in faces for v in f}); c, F = worst_dart(faces, x[:-1], x[-1]); pool.append((F, n))
    for f in (cone(127, 'balanced'), cone(127, 'fan'), nested_triangles(40), stacked(120, rng),
              flip_mix(sphere_hull(120, nr), 3600, rng)): add(f)
    for rnd in range(6):
        t = time.time()
        x, val = optimise([F for F, _ in pool], [n for _, n in pool], x)
        found = []
        for start in ('uniform', 'stacked'):
            f = flip_mix(sphere_hull(120, nr), 3600, rng) if start == 'uniform' else stacked(120, rng)
            g = climb(f, x[:-1], x[-1], 3000, rng)
            c, F = worst_dart(g, x[:-1], x[-1]); pool.append((F, 120)); found.append(c / 120)
        pr = {s: round(math.exp(v) / sum(math.exp(w) for w in x[:5]), 3) for s, v in zip(SYMS[:5], x[:5])}
        print(f"round {rnd}: minimax over pool {val:.3f} bits/vertex; adversary finds {max(found):.3f}; ring probs {pr}, rho {1/(1+math.exp(-x[-1])):.2f}  [{time.time()-t:.0f}s]", flush=True)
    np.save('minimax5_theta.npy', x)
