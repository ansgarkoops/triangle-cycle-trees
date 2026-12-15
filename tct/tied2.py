"""Product-form ("peeling") location predictor for the TCT symbols.

When the face on the current edge of an unexplored polygon of perimeter `per` has its third
vertex ON the polygon at position i (cutting off a polygon with i+1 sides and leaving one with
per-i sides), a Boltzmann-type family gives   P(i) ~ z[i+1] * z[per-i]   over the admissible i.
z[.] is ONE learned sequence (bucketed sizes), trained online by Adagrad on the multinomial
log-likelihood -- nothing family specific is built in (initial z[s] ~ 1/s).  The predictor is used
only as an extra input of the mixing engine (cm2.Engine ext=...): the probability of the lining
side, and the hazard of every unary location step.  Decoder and encoder run the same updates."""
import math

NB = 24
def _b(s): return s - 2 if s < 18 else 16 if s < 22 else 17 if s < 28 else 18 if s < 38 else 19 if s < 58 else 20 if s < 98 else 21
BT = [0, 0] + [_b(s) for s in range(2, 99)]            # size -> bucket for size <= 98
LAST = 21


class Tied:
    def __init__(self, lr=0.4):
        self.al = [-math.log(max(s, 2)) for s in list(range(2, 18)) + [20, 25, 33, 48, 78, 150]] + [0.0] * (NB - 22)
        self.ea = [math.exp(x) for x in self.al]
        self.G = [1e-3] * NB; self.lr = lr
        self.sides = None

    def _w(self, i):
        per = self.per; s1 = i + 1; s2 = per - i
        return self.ea[BT[s1] if s1 < 99 else LAST] * self.ea[BT[s2] if s2 < 99 else LAST]

    def _sum(self, lo, hi):
        if hi < lo: return 0.0
        w = self._w; per = self.per
        if hi - lo < 220: return sum(w(i) for i in range(lo, hi + 1))
        a_end = min(hi, 97); c_start = max(lo, per - 98, a_end + 1)
        t = sum(w(i) for i in range(lo, a_end + 1)) + sum(w(i) for i in range(c_start, hi + 1))
        mid = c_start - a_end - 1
        return t + mid * self.ea[LAST] * self.ea[LAST]

    def prepare(self, per, sides):
        """sides: list of (lo, hi) admissible position ranges (position = polygon cut size - 1)"""
        self.per = per; self.sides = sides
        self.S = [self._sum(lo, hi) for lo, hi in sides]
        self.tail = list(self.S)

    def p_side0(self):
        t = self.S[0] + self.S[1]
        return self.S[0] / t if t > 0 else 0.5

    def hazard(self, side, i):
        """P(position == i | position >= i on this side); call for consecutive i, then skip(i) if 'no'"""
        t = self.tail[side]; w = self._w(i)
        return w / t if t > w else 0.999

    def skip(self, side, i):
        self.tail[side] -= self._w(i)

    def update(self, i):
        """the position turned out to be i (on any side): one Adagrad step on log z"""
        per = self.per; tot = sum(self.S)
        if tot <= 0: return
        g = [0.0] * NB; ea = self.ea
        for lo, hi in self.sides:
            if hi < lo: continue
            if hi - lo < 220: rng = range(lo, hi + 1); mid = 0
            else:
                a_end = min(hi, 97); c_start = max(lo, per - 98, a_end + 1)
                rng = list(range(lo, a_end + 1)) + list(range(c_start, hi + 1)); mid = c_start - a_end - 1
            for x in rng:
                s1 = x + 1; s2 = per - x
                b1 = BT[s1] if s1 < 99 else LAST; b2 = BT[s2] if s2 < 99 else LAST
                p = ea[b1] * ea[b2] / tot
                g[b1] -= p; g[b2] -= p
            if mid: g[LAST] -= 2 * mid * ea[LAST] * ea[LAST] / tot
        s1 = i + 1; s2 = per - i
        g[BT[s1] if s1 < 99 else LAST] += 1.0; g[BT[s2] if s2 < 99 else LAST] += 1.0
        al = self.al; G = self.G; lr = self.lr
        for b in range(NB):
            x = g[b]
            if x != 0.0:
                G[b] += x * x
                v = al[b] + lr * x / math.sqrt(G[b])
                if v > 8.0: v = 8.0
                elif v < -12.0: v = -12.0
                al[b] = v; ea[b] = math.exp(v)
