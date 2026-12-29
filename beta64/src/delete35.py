"""Site reflection after deleting and reinserting fixed plane faces."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
import numpy as np
import proved
from coef19 import B, parameters

S = 10**22
c = parameters()[0]
a = proved.alphas()
# h = (chi_3 + chi_bar3)/6. Basis order 1, 3, bar3, 6, bar6, 8, H.
h = [Q(v, 6) for v in (0, 1, 1, 0, 0, 0, 0)]
hh = [Q(v, 36) for v in (2, 1, 1, 1, 1, 2, 0)]
one = (Q(1), Q(1))


def plus(*args):
    return tuple(sum(side) for side in zip(*args))


def times(*args):
    lo, hi = one
    for x, y in args:
        v = lo*x, lo*y, hi*x, hi*y
        lo, hi = min(v), max(v)
    return lo, hi


def scaled(x, factor):
    return times(x, (factor, factor))


@lru_cache(None)
def exponential(x):
    # The degree-50 Taylor tail is absolutely bounded by a geometric sum.
    z = abs(x)
    assert z <= B
    term = value = Q(1)
    for j in range(1, 51):
        term *= x/j
        value += term
    tail = abs(term)*z/51/(1-z/52)
    assert value > tail
    return (value-tail)/c[1], (value+tail)/c[0]


@lru_cache(None)
def weight(anchor, contact):
    assert type(contact) is int and -10 < contact < 20
    assert type(anchor) is int and anchor in (-1, 0, 1)
    u = Q(contact, 20)
    eu = exponential(B*u)
    k = (Q(0), Q(0))
    if anchor:
        t = Q(-1, 2) if anchor < 0 else Q(1)
        k = scaled(plus(exponential(B*t), scaled(eu, -1-B*(t-u))), (t-u)**(-2))
    result = []
    for j in range(6):
        linear = (1-B*u)*int(j == 0) + B*h[j]
        square = hh[j] - 2*u*h[j] + u*u*int(j == 0)
        p = plus(scaled(eu, linear), scaled(k, square))
        reciprocal = 1/a[j][1], 1/a[j][0]
        d = plus(one, scaled(times(p, reciprocal), -1))
        result.append(scaled(d, -1 if anchor > 0 else 1))
    result.append(scaled(one, -1 if anchor > 0 else 1))
    return tuple(result)


@lru_cache(maxsize=6)
def grouping(layout):
    # proved.baseidx has already conjugated the negative axial slot.
    ix, n = proved.baseidx()
    cls = (0, 1, 1, 3, 3, 5, 6)
    groups, ids = {}, []
    for labels in product(cls, repeat=4):
        key = tuple(tuple(sorted(i for i, k in zip(labels, layout) if k == t))
                    for t in 'DT')
        ids.append(groups.setdefault(key, len(groups)))
    labels = ix*len(groups)+np.tile(ids, 49)
    codes, indices = np.unique(labels, return_inverse=True)
    return (indices, tuple(groups),
            [(int(i//len(groups)), int(i % len(groups))) for i in codes])


@lru_cache(maxsize=12)
def coefficients(layout, anchor, contact):
    w = weight(anchor, contact)
    _, groups, _ = grouping(layout)
    out = []
    for d, t in groups:
        if 6 in t:
            out.append((0, 0))
            continue
        lo, hi = times(*(w[i] for i in d), *((1/a[i][1], 1/a[i][0]) for i in t))
        out.append((int(lo*S//1), int(-(-hi*S//1))))
    return out


def row(layout, anchor, contact, vec):
    assert len(layout) == 4 and 'D' in layout and set(layout) <= set('ITVD')
    assert len(vec) == 7*3**layout.count('T')
    assert all(type(x) is int and abs(x) <= 10000 for x in vec)
    factors = [proved.tensor('I' if t == 'D' else t) for t in layout]
    mag = max(map(abs, vec))**2
    assert mag and 7**6*3**4*mag < 2**63
    v = np.array(vec, dtype=np.int64).reshape([7]+[m.shape[1] for m in factors])
    y = np.multiply.outer(v, v).transpose(0, 5, 1, 6, 2, 7, 3, 8, 4, 9)
    for m in factors:
        y = np.tensordot(y, m, axes=([2, 3], [1, 2]))
    sub, groups, codes = grouping(layout)
    co = coefficients(layout, anchor, contact)
    packed = np.zeros(len(codes), dtype=np.int64)
    np.add.at(packed, sub, y.ravel())
    out = [0]*1523
    for k in np.flatnonzero(packed):
        i, g = codes[k]
        if i < 1523:
            x = int(packed[k])
            out[i] += x*co[g][int(x > 0)]
    n = proved.baseidx()[1]
    return {4735+i: v for i, h0 in enumerate(out) if h0
            and (v := proved.ceil(h0*10**12, int(n[i])*S*mag))}


def append(s, plan):
    proved.setkeys(s.k)
    for profile in plan:
        s.ge('delete35.plane', row(*profile))
