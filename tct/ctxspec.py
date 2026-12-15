"""Context specifications as data.  A spec for one decision kind is a list of contexts, each a
list of (feature name, transform name); compile_spec turns it into one fast function
F -> tuple of context tuples.  Used identically by the TCT model (model2) and Edgebreaker (eb2)."""


def cap(x, c): return x if x < c else c
def c1(x): return x if x < 1 else 1
def c2(x): return x if x < 2 else 2
def c3(x): return x if x < 3 else 3
def c4(x): return x if x < 4 else 4
def c6(x): return x if x < 6 else 6
def c9(x): return x if x < 9 else 9
def l4(x): return x if x < 4 else 4 if x < 6 else 5 if x < 9 else 6 if x < 16 else 7
def lgf(x):
    return x if x < 9 else 9 if x < 11 else 10 if x < 13 else 11 if x < 17 else 12 if x < 25 else 13 if x < 41 else 14 if x < 81 else 15
def idt(x): return x

TR = {'c1': c1, 'c2': c2, 'c3': c3, 'c4': c4, 'c6': c6, 'c9': c9, 'l4': l4, 'lgf': lgf, 'id': idt}
NUMERIC = ('c1', 'c2', 'c3', 'c4', 'c6', 'c9', 'l4', 'lgf')


def compile_ctx(ctx, names):
    """one context -> function F -> tuple"""
    parts = [(f'F[{names.index(f)}]' if t == 'id' else f'{t}(F[{names.index(f)}])') for f, t in ctx]
    return eval('lambda F: (' + ''.join(p + ', ' for p in parts) + ')', dict(TR))


def compile_spec(spec, names):
    """list of contexts -> function F -> tuple of tuples"""
    parts = []
    for ctx in spec:
        parts.append('(' + ''.join((f'F[{names.index(f)}]' if t == 'id' else f'{t}(F[{names.index(f)}])') + ', ' for f, t in ctx) + ')')
    return eval('lambda F: (' + ''.join(p + ', ' for p in parts) + ')', dict(TR))
