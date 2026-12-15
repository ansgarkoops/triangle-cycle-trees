"""Worst-case study, steps 1-2: fixed (non-adaptive) prefix codes for the peeling symbols.

A recorder model logs every decision of lazy2.tct_run together with the number of
choices the decoder sees:
   start of a region with lining k :  'I'  or  T(m), m in 2..k-1        (k-2 positions)
   ring step                       :  N, L(d) d in 1..rem, P(q) q in 1..b
Three fixed codes are priced on that log (all decodable: every range is decoder-known).
"""
import math
from lazy2 import tct_run


def gamma(x):                      # Elias gamma length, x >= 1
    return 2 * int(math.log2(x)) + 1


class Rec:
    def __init__(self): self.log = []
    def root(self, d): self.log.append(('root', d)); return d
    def start(self, S, sym): self.log.append(('start', S.k, sym)); return sym
    def peel(self, S, sym): self.log.append(('peel', S.rem, S.b, sym)); return sym


def record(faces, r, v0):
    m = Rec(); tct_run(m, faces, r, v0); return m.log


def unary(v, M):                   # v in 0..M-1, last value implied
    return 0 if M <= 1 else (v + 1 if v < M - 1 else M - 1)


def near(v, M):                    # v in 0..M-1: nearer end + gamma of the distance from it
    if M <= 1: return 0
    if M == 2: return 1
    return 1 + gamma(min(v, M - 1 - v) + 1)


def price(log, code):
    if code == 'W': return priceW(log)
    bits = 0
    for e in log:
        if e[0] == 'root': bits += gamma(e[1]); continue
        if e[0] == 'start':
            _, k, sym = e
            bits += 1                                    # I or T
            if sym != 'I': bits += (unary if code == 'A' else near)(sym[1] - 2, k - 2)
            continue
        _, rem, b, sym = e
        cand = rem + b
        if code in ('A', 'B'):
            if cand: bits += 1                           # new vertex or not
            if sym[0] == 'N': continue
            if rem and b: bits += 1                      # lining side or path side
            M = rem if sym[0] == 'L' else b
            bits += (unary if code == 'A' else near)(sym[1] - 1, M)
        else:                                            # code C: Edgebreaker-like short codes
            opts = ['N'] + (['L1'] if rem else []) + (['P1'] if b else []) + \
                   (['rest'] if rem > 1 or b > 1 else [])
            s = 'N' if sym[0] == 'N' else ('L1' if sym == ('L', 1) else 'P1' if sym == ('P', 1) else 'rest')
            i = opts.index(s)
            bits += 0 if len(opts) == 1 else (i + 1 if i < len(opts) - 1 else len(opts) - 1)
            if s == 'rest':
                sides = (['L'] if rem > 1 else []) + (['P'] if b > 1 else [])
                if len(sides) == 2: bits += 1
                M = (rem if sym[0] == 'L' else b) - 1
                bits += near(sym[1] - 2, M)
    return bits


CODES = ('A', 'B', 'C')


def priceW(log):
    """Code W (the code of Theorem 11): every range is decoder-known.
       root: gamma(d)
       start (k >= 3):  I -> '0'      T(m) -> '1' + end bit + gamma(min(m-2, k-1-m) + 1)
       ring:            N -> '0'      L(1) -> '10'
                        L(d>=2) -> '110' + end bit + gamma(min(d-2, rem-d) + 1)
                        P(q) -> '111' + unary(q)  (q bits)"""
    bits = 0
    for e in log:
        if e[0] == 'root': bits += gamma(e[1]); continue
        if e[0] == 'start':
            _, k, sym = e
            bits += 1 if sym == 'I' else 2 + gamma(min(sym[1] - 2, k - 1 - sym[1]) + 1)
            continue
        _, rem, b, sym = e
        if sym[0] == 'N': bits += 1
        elif sym == ('L', 1): bits += 2
        elif sym[0] == 'L': bits += 4 + gamma(min(sym[1] - 2, rem - sym[1]) + 1)
        else: bits += 3 + sym[1]
    return bits
