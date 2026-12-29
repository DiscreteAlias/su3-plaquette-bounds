"""Exact checks for a simultaneous one-face measure and its dual polynomial."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, lcm
import numpy as np

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import boundary35
import proved
from graph19 import read

DEG = 18
DIMENSIONS = (5, 2)
RANKS = (60, 12)


@lru_cache(None)
def constants():
    lo, hi, az, _ = boundary35.enclosure()
    return (hi-lo)/(hi+lo), tuple(2*v/(hi+lo) for v in az)


def symmetric(x, n):
    assert len(x) == n and all(len(row) == n for row in x)
    assert all(type(v) is int for row in x for v in row)
    a = np.array(x, dtype=object)
    assert np.array_equal(a, a.T)
    return a


def psd(a):
    """Exact Schur complements with positive scaling. Zero pivots included."""
    assert np.array_equal(a, a.T)
    for i in range(len(a)):
        p = a[i, i]
        if p < 0:
            return False
        if p == 0:
            if any(a[i, i+1:]):
                return False
            continue
        v = a[i+1:, i]
        a = a.copy()
        a[i+1:, i+1:] = p*a[i+1:, i+1:]-np.outer(v, v)
    return True


@lru_cache(None)
def bernstein():
    """Columns for 1, z, z^2 and p(z) at z=2t-1 in one integer scale."""
    _, poly = constants()
    powers = []
    for j in range(DEG+1):
        powers.append([sum(Q(comb(j, k)*2**k*(-1)**(j-k)*comb(i, k), comb(DEG, k))
                           for k in range(min(i, j)+1)) for i in range(DEG+1)])
    f = [sum(a*b for a, b in zip(poly, col)) for col in zip(*powers)]
    b = [*powers[:3], f]
    scale = lcm(*(v.denominator for row in b for v in row))
    return tuple(tuple(int(v*scale) for v in col) for col in zip(*b))


def positive_interval(b, depth=25):
    """Prove the whole matrix polynomial PSD by dyadic subdivision."""
    if all(psd(m) for m in b):
        return 1
    assert depth > 0 and psd(b[0]) and psd(b[-1])
    left, right = [], []
    while b:
        scale = 1 << (len(b)-1)
        left.append(scale*b[0])
        right.append(scale*b[-1])
        b = [a+c for a, c in zip(b, b[1:])]
    return positive_interval(left, depth-1)+positive_interval(right[::-1], depth-1)


def validate(group, n):
    assert len(group) == 5
    a, b, c, w, h = [symmetric(g, n) for g in group]
    radius, _ = constants()
    for sign in (-1, 1):
        r = 1+sign*radius
        assert psd(r.denominator*w-r.numerator*h)
    return positive_interval([x*a+y*b+z*c+p*h for x, y, z, p in bernstein()])


@lru_cache(None)
def coefficients():
    return (*boundary35.observable_maps(), [(Q(1), Q(1))]*7)


def ordered_weights(groups):
    matrices = np.zeros((4, 7, 7), dtype=object)
    assert len(groups) == 2
    leaves = []
    for g, p, n in zip(groups, boundary35.blocks(), DIMENSIONS):
        leaves.append(validate(g, n))
        matrices += p.astype(object)@np.array(g[:4], dtype=object)@p.T
    out = []
    for a in range(7):
        for b in range(7):
            for i in range(7):
                out.append(sum(v*c[i][int(v >= 0)]
                               for v, c in zip(matrices[:, a, b], coefficients())))
    return out, leaves


def projected(keys, groups):
    """One upward-rounded coefficient per vertex orbit."""
    proved.setkeys(keys)
    ix, sizes = proved.baseidx()
    w, leaves = ordered_weights(groups)
    common = lcm(*(v.denominator for v in w))
    totals = [0]*1524
    for weight, slots in zip(w, ix.reshape(343, 343)):
        price = int(weight*common)
        if price:
            for k in slots:
                totals[int(k)] += price
    row = {4735+i: v for i, t in enumerate(totals[:1523])
           if (v := proved.ceil(t, common*int(sizes[i])))}
    assert row
    return row, leaves


def projected_again(keys, groups):
    """Accumulate by orbit and ordered triple, using exact fractions."""
    proved.setkeys(keys)
    ix, sizes = proved.baseidx()
    w, _ = ordered_weights(groups)
    ids, cnt = np.unique(ix*343+np.arange(len(ix))//343, return_counts=True)
    totals = [Q(0)]*1523
    for key, count in zip(ids, cnt):
        orbit, slot = divmod(int(key), 343)
        if orbit < 1523:
            totals[orbit] += int(count)*w[slot]
    answer = {}
    for i, r in enumerate(totals):
        r /= int(sizes[i])
        a, b = divmod(r.numerator, r.denominator)
        if a+bool(b):
            answer[4735+i] = a+bool(b)
    return answer


def measure_rhs(keys, x, unit, p):
    """Rigorous entrywise enclosures in the upper triangle of each observable."""
    proved.setkeys(keys)
    c, scale = boundary35.slices(x, unit)
    d = p.shape[1]
    out = []
    for row in coefficients():
        for i in range(d):
            for j in range(i, d):
                factors = [int(p[:, i]@c[:, :, k]@p[:, j]) for k in range(7)]
                out.append(tuple(sum(t*r[h ^ (t < 0)] for t, r in zip(factors, row))/scale
                                 for h in (0, 1)))
    return out


def column(z, direction, scale):
    assert type(z) is int and -scale <= z <= scale
    assert any(direction) and all(type(v) is int and abs(v) <= scale for v in direction)
    _, poly = constants()
    z = Q(z, scale)
    power = sum(a*z**k for k, a in enumerate(poly))
    assert power > 0
    return [f*Q(a*b, scale**2) for f in (Q(1), z, z*z, power)
            for i, a in enumerate(direction) for b in direction[i:]]


def representation(keys, x, unit, index, data, *, uniform=False):
    """Existence of positive weights by an interval residual test."""
    p = boundary35.blocks()[index]
    n, k = DIMENSIONS[index], RANKS[index]
    rhs = measure_rhs(keys, x, unit, p)
    scale, atoms, den, weights, inverse = data
    assert type(scale) is type(den) is int and scale > 0 and den > 0
    assert len(atoms) == len(weights) == len(inverse) == len(rhs) == k
    assert all(len(v) == n for z, v in atoms)
    assert all(type(w) is int and w > 0 for w in weights)
    assert all(len(r) == k and all(type(t) is int for t in r) for r in inverse)
    # Enclose A and b by integers at a common precision. The trial
    # weights and the approximate inverse each have denominator den.
    prec = 10**48
    a = np.array([[int(t*prec//1) for t in column(z, v, scale)] for z, v in atoms],
                 dtype=object).T
    left = np.array([int(lo*prec//1) for lo, hi in rhs], dtype=object)
    right = np.array([int(-((-hi*prec)//1)) for lo, hi in rhs], dtype=object)
    w = np.array(weights, dtype=object)
    r = np.array(inverse, dtype=object)
    h = prec*den
    # Each entry has one unit of rounding error. For the uniform test
    # allow every fourth-slot value f between p/(1+delta) and p/(1-delta).
    radius = np.ones_like(a)
    if uniform:
        delta, _ = constants()
        factor = delta/(1-delta)
        assert 0 < delta < 1 and k == 4*(n*(n+1)//2)
        start = 3*k//4
        v = (np.abs(a[start:])+1)*factor.numerator
        radius[start:] += -((-v)//factor.denominator)
    assert np.all(radius >= 1)
    # ||I - R A||_infty <= eta / h.
    eta = max((np.abs(h*np.eye(k, dtype=object)-r@a)+np.abs(r)@radius).sum(axis=1))
    assert eta < h
    # ||R (b-A w)||_infty <= error / (h den).
    residual = left*den-a@w
    width = (right-left)*den+radius@w
    error = max(np.abs(r@residual)+np.abs(r)@width)
    assert error < (h-eta)*min(weights)
    return Q(min(weights), den)-Q(error, (h-eta)*den)


def previous(keys):
    """The input of the simultaneous refit separates the two symmetry blocks."""
    from follow35 import GRID, rounded
    trial = rounded(read('search35'))
    data = read('even36')
    radius = representation(keys, trial, GRID, 0, data)
    assert radius > Q(7, 10**7)

    # W itself is a necessary positive matrix. Take its quadratic form
    # in (1,4) on the odd block. Multiplication by 96 clears orbit sizes.
    blocks = [np.zeros((5, n, n), dtype=object) for n in DIMENSIONS]
    blocks[1][3] = 96*np.outer([1, 4], [1, 4])
    groups = [g.tolist() for g in blocks]
    row, leaves = projected(keys, groups)
    assert projected_again(keys, groups) == row
    assert leaves == [1, 1] and len(row) == 971 and max(map(abs, row.values())) == 1536
    assert sum(t*trial[j] for j, t in row.items()) == -32326779910240
    assert 32326779910240 > Q(21, 100000)*GRID*1536

    # Reject an invalid measure even if its proposed weights are positive.
    bad = list(data)
    bad[4] = [[0]*60 for _ in range(60)]
    try:
        representation(keys, trial, GRID, 0, bad)
    except AssertionError:
        pass
    else:
        raise AssertionError('Accepted a zero approximate inverse')
    print('Previous refit, even block represented and odd block excluded PASS', flush=True)


if __name__ == '__main__':
    from check_path31 import Quick
    previous(Quick().k)
