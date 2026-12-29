"""Coupling-six interface to the shared Wilson character sums.

Only the isolated row generator imports this interface. Other replays keep
their own coupling. Always pass six explicitly to the underlying functions.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from collections import Counter
from itertools import product
from beta64.src import coef19 as core

B = F(6)
dim, shifts = core.dim, core.shifts


def sums(beta=B, n=60):
    assert beta == B
    return core.sums(B, n)


def parameters(beta=B):
    assert beta == B
    return core.parameters(B)
