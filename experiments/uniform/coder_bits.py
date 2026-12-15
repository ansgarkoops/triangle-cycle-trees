# coder_bits.py  version 1.1  (2026-12-13: relative paths for the public release)
"""Paper's headline TCT coder (lazy2 + cm2 context mixing with the product-form predictor, contexts as tuned
for Section 7) on a given triangulation: ideal bits per vertex, as in compare2.py's 'CM+P' column."""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tct'))
from lazy2 import tct_run
from model2 import Model
from cm2 import Engine


def tct_bpv(f, r, v0):
    n = len({v for x in f for v in x})
    e = Engine('cm'); tct_run(Model(e), f, r, v0)
    return e.total() / n
