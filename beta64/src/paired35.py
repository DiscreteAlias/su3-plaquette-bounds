"""Two interpolation contacts in a single site-reflection matrix."""
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
import delete35 as d
import proved
from coef19 import B


@lru_cache(None)
def coupling(i, j):
    """A rational lower bound for t/sinh(t) from its reciprocal series."""
    t = B*abs(i-j)/40
    assert 0 < t < 5
    term = total = Q(1)
    for k in range(1, 21):
        term *= t*t/((2*k)*(2*k+1))
        total += term
    ratio = t*t/(42*43)
    return 1/(total+term*ratio/(1-ratio))


@lru_cache(None)
def mixed(anchor, i, j):
    if i == j:
        return d.weight(anchor, i)
    a = Q(-1, 2) if anchor < 0 else Q(1)
    nodes = [a, Q(i, 20), Q(j, 20)]
    g = coupling(i, j) * (1 if anchor < 0 else -1)
    out = []
    for k in range(6):
        parts = []
        for r in range(3):
            x, u, v = [nodes[(r+m) % 3] for m in range(3)]
            num = d.hh[k]-(u+v)*d.h[k]+u*v*int(k == 0)
            parts.append(d.scaled(d.exponential(B*x), num/((x-u)*(x-v))))
        inv = 1/d.a[k][1], 1/d.a[k][0]
        out.append(d.scaled(d.plus(d.one, d.scaled(d.times(d.plus(*parts), inv), -1)), g))
    return tuple(out)+((g, g),)


@lru_cache(96)
def coeff(layout, anchor, i, j):
    weights = mixed(anchor, i, j)
    _, groups, _ = d.grouping(layout)
    result = []
    for (k,), t in groups:
        if 6 in t:
            result.append((0, 0))
        else:
            lo, hi = d.times(weights[k], *((1/d.a[r][1], 1/d.a[r][0]) for r in t))
            result.append((int(lo*d.S//1), int(-(-hi*d.S//1))))
    return result


def row(tail, anchor, i, j, left, right):
    assert len(tail) == 3 and set(tail) <= set('ITV')
    assert all(type(k) is int for k in (anchor, i, j))
    assert anchor in (-1, 1) and -10 < i < j < 20
    assert len(left) == len(right) == 7*3**tail.count('T')
    assert all(type(v) is int and abs(v) <= 10000 for v in left+right)
    layout = 'D'+tail
    factors = [proved.tensor(t) for t in 'I'+tail]
    shape = [7]+[m.shape[1] for m in factors]
    X, Y = [np.array(v, dtype=np.int64).reshape(shape) for v in (left, right)]
    mag = max(map(abs, left+right))**2
    assert mag and 7**6*3**3*mag < 2**63
    sub, _, codes = d.grouping(layout)
    out = [0]*1523
    for u, v, a, b, multiplicity in [(i,i,X,X,1), (i,j,X,Y,2), (j,j,Y,Y,1)]:
        terms = np.multiply.outer(a, b).transpose(0,5,1,6,2,7,3,8,4,9)
        for mat in factors:
            terms = np.tensordot(terms, mat, axes=([2,3],[1,2]))
        prices = coeff(layout, anchor, u, v)
        packed = np.zeros(len(codes), dtype=np.int64)
        np.add.at(packed, sub, terms.ravel())
        for k in np.flatnonzero(packed):
            slot, g = codes[k]
            if slot < 1523:
                t = int(packed[k])
                out[slot] += multiplicity*t*prices[g][int(t > 0)]
    sizes = proved.baseidx()[1]
    return {4735+k: w for k, v in enumerate(out) if v and
            (w := proved.ceil(v*10**12, int(sizes[k])*d.S*mag))}


def append(s, plan):
    proved.setkeys(s.k)
    for profile in plan:
        s.ge('paired35', row(*profile))


def strictness():
    """The scalar representations in the proof exist, while the joint price fails."""
    assert B == Q(32, 5)
    assert B/2 < 4 and B**3/(6*3**4) > Q(1, 2)
    epsilon, eta = Q(1, 10000), Q(1, 1000)
    assert epsilon/64 > eta**2 and Q(1, 64)-epsilon > eta
    rho = coupling(0, 10)
    assert Q(1, 2) < rho < 1
    assert 2*epsilon-2*eta*rho < 0
