"""Greedy context selection, the SAME procedure for TCT and Edgebreaker.

Input : records[family][kind] = list of (F, y) binary decisions with raw decoder-known features,
        names[kind] = feature names, cat[kind] = categorical features (identity transform only).
Phase A: the single KT context (ctxs[0]) -- coordinate-greedy over (feature, transform), minimising
         the summed adaptive KT cost over the tuning families.
Phase B: further contexts for the mixing engine, grown one at a time by the same coordinate-greedy
         rule, minimising the cm2.Engine cost of all contexts chosen so far plus the candidate.
Only the tuning graphs (graphs2.tune_graph, seed 777) are used -- never the benchmark graphs."""
import math, sys, time
from cm2 import Engine
from ctxspec import TR, NUMERIC, compile_ctx


def kt_cost(recs, fn):
    tab = {}; bits = 0.0
    for F, y in recs:
        cx = fn(F); c = tab.get(cx)
        if c is None: c = tab[cx] = [0, 0]
        bits -= math.log((c[y] + 0.5) / (c[0] + c[1] + 1.0)); c[y] += 1
    return bits / math.log(2)


def cm_cost(fixed, new, ys):
    E = Engine('cm'); bit = E.bit
    if fixed is None:
        for cx, y in zip(new, ys): bit(0, (cx,), y)
    else:
        for fx, cx, y in zip(fixed, new, ys): bit(0, fx + (cx,), y)
    return E.total()


def moves(sel, names, cat):
    for f in names:
        for t in (('id',) if f in cat else NUMERIC) + (None,):
            if sel.get(f) == t: continue
            s2 = dict(sel)
            if t is None: s2.pop(f, None)
            else: s2[f] = t
            yield s2


def search_kind(kind, recs, names, cat, maxctx=6, thr=4.0, thr_ctx=25.0, out=sys.stdout):
    """recs: list over families of record lists.  Returns the spec (list of contexts)."""
    t0 = time.time()
    ys = [[y for _, y in r] for r in recs]
    def as_ctx(sel): return sorted(sel.items())
    # ---- phase A
    sel = {}; best = sum(kt_cost(r, compile_ctx(as_ctx(sel), names)) for r in recs)
    while True:
        cand = [(sum(kt_cost(r, compile_ctx(as_ctx(s2), names)) for r in recs), as_ctx(s2), s2) for s2 in moves(sel, names, cat)]
        c, _, s2 = min(cand, key=lambda t: (t[0], t[1]))
        if c > best - thr: break
        best, sel = c, s2
    spec = [as_ctx(sel)]
    print(f'{kind}: KT primary {best:.0f} bits {spec[0]}  [{time.time()-t0:.0f}s]', file=out, flush=True)
    # ---- phase B
    fixed = [[(compile_ctx(spec[0], names)(F),) for F, _ in r] for r in recs]
    cur = sum(cm_cost(None, [fx[0] for fx in f], y) for f, y in zip(fixed, ys))
    while len(spec) < maxctx:
        sel = {}
        def cost(s):
            fn = compile_ctx(as_ctx(s), names)
            return sum(cm_cost(f, [fn(F) for F, _ in r], y) for f, r, y in zip(fixed, recs, ys))
        best = cost(sel)
        while True:
            cand = [(cost(s2), as_ctx(s2), s2) for s2 in moves(sel, names, cat)]
            c, _, s2 = min(cand, key=lambda t: (t[0], t[1]))
            if c > best - thr: break
            best, sel = c, s2
        if best > cur - thr_ctx or not sel: break
        cur = best; spec.append(as_ctx(sel))
        fn = compile_ctx(spec[-1], names)
        fixed = [[fx + (fn(F),) for fx, (F, _) in zip(f, r)] for f, r in zip(fixed, recs)]
        print(f'{kind}: + ctx {len(spec)} -> CM {cur:.0f} bits {spec[-1]}  [{time.time()-t0:.0f}s]', file=out, flush=True)
    return spec
