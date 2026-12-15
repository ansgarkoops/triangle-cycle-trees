# tct_code.py  version 1.0  (2026-11-28)
"""Real bit stream for the tree form: adaptive arithmetic coding of tct_tree's symbols.

    from tct_code import compress, decompress
    data = compress(faces, r, v0)          # bytes
    faces2 = decompress(data)              # the same triangulation, vertices relabelled 0, 1, 2, ...

Nothing else is stored: no header, no lengths. The decoder reads exactly as many symbols as the
graph needs (every M(T) is a self-delimiting preorder tree, and the TC tree ends when no pockets
are left). The number of vertices follows from the decoded graph.

Coder: integer arithmetic coder (Witten, Neal and Cleary, 32-bit), one adaptive frequency table per
symbol kind and context (tct_tree.CONTEXTS); every table starts with count 1 per symbol and adds 2
per occurrence, halving all counts when the total passes 2**16.
"""
from collections import defaultdict
from tct_tree import encode_tree, run, ALPHA

TOP = (1 << 32) - 1
HALF, Q1, Q3 = 1 << 31, 1 << 30, 3 << 30
LIMIT = 1 << 16


class Model:
    def __init__(self):
        self.tab = {}

    def freqs(self, kind, key):
        t = self.tab.get((kind, key))
        if t is None:
            t = self.tab[(kind, key)] = [1] * len(ALPHA[kind])
        return t

    @staticmethod
    def update(t, s):
        t[s] += 2
        if sum(t) > LIMIT:
            for i in range(len(t)): t[i] = (t[i] + 1) // 2


class Encoder(Model):
    def __init__(self):
        super().__init__()
        self.low, self.high, self.pending, self.bits = 0, TOP, 0, []
        self.count = defaultdict(int)                # symbols written per kind (for statistics)

    def _bit(self, b):
        self.bits.append(b)
        self.bits.extend([1 - b] * self.pending); self.pending = 0

    def put(self, kind, key, value):
        t = self.freqs(kind, key); s = ALPHA[kind].index(value)
        lo = sum(t[:s]); hi = lo + t[s]; tot = sum(t)
        rng = self.high - self.low + 1
        self.high = self.low + rng * hi // tot - 1
        self.low = self.low + rng * lo // tot
        while True:
            if self.high < HALF: self._bit(0)
            elif self.low >= HALF: self._bit(1); self.low -= HALF; self.high -= HALF
            elif self.low >= Q1 and self.high < Q3: self.pending += 1; self.low -= Q1; self.high -= Q1
            else: break
            self.low = 2 * self.low; self.high = 2 * self.high + 1
        self.update(t, s); self.count[kind] += 1

    def finish(self):
        self.pending += 1
        self._bit(0 if self.low < Q1 else 1)
        b = self.bits + [0] * (-len(self.bits) % 8)
        return bytes(int(''.join(map(str, b[i:i + 8])), 2) for i in range(0, len(b), 8))


class Decoder(Model):
    def __init__(self, data):
        super().__init__()
        self.stream = (b >> (7 - i) & 1 for byte in data for b in (byte,) for i in range(8))
        self.low, self.high, self.value = 0, TOP, 0
        for _ in range(32): self.value = 2 * self.value + self._next()

    def _next(self):
        return next(self.stream, 0)

    def get(self, kind, key):
        t = self.freqs(kind, key); tot = sum(t)
        rng = self.high - self.low + 1
        cnt = ((self.value - self.low + 1) * tot - 1) // rng
        s, lo = 0, 0
        while lo + t[s] <= cnt: lo += t[s]; s += 1
        hi = lo + t[s]
        self.high = self.low + rng * hi // tot - 1
        self.low = self.low + rng * lo // tot
        while True:
            if self.high < HALF: pass
            elif self.low >= HALF: self.value -= HALF; self.low -= HALF; self.high -= HALF
            elif self.low >= Q1 and self.high < Q3: self.value -= Q1; self.low -= Q1; self.high -= Q1
            else: break
            self.low = 2 * self.low; self.high = 2 * self.high + 1
            self.value = 2 * self.value + self._next()
        self.update(t, s)
        return ALPHA[kind][s]


def compress(faces, r, v0, ctx=None):
    code = encode_tree(faces, r, v0)
    E = Encoder()
    run(code, E, ctx=ctx)
    data = E.finish()
    compress.last = dict(label=code['label'], symbols=dict(E.count))
    return data


def decompress(data, ctx=None):
    return run(None, Decoder(data), decoding=True, ctx=ctx)


def check_bytes(faces, r, v0):
    """compress, decompress, compare face sets; returns the number of bytes."""
    data = compress(faces, r, v0)
    lab = compress.last['label']
    got = {frozenset(f) for f in decompress(data)}
    assert got == {frozenset(lab[v] for v in f) for f in faces}, 'decompressed graph differs'
    return len(data)
