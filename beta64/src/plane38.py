"""Four fixed faces, with one axial vector, at beta = 32/5."""
from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
from functools import lru_cache
from math import ceil, floor
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise SystemExit('Enable assertions.')
if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent))
import boundary35
import delete35
import proved
import two37
from graph19 import read
from benchmark36 import dot

PAIRS = tuple(combinations_with_replacement(range(4), 2))
ORBITS = tuple(combinations_with_replacement(range(10), 2))
SCALE = 10**30


def profiles():
    """Every product of four measured functions occurs once up to symmetry."""
    def canon(i, j, k, l):
        p = tuple(sorted((i, j)))
        q = tuple(sorted((k, l)))
        return tuple(sorted((PAIRS.index(p), PAIRS.index(q))))
    assert PAIRS == two37.PAIRS
    assert {canon(*u) for u in product(range(4), repeat=4)} == set(ORBITS)
    assert len(ORBITS) == 55
    assert [i for i, j in ORBITS if j == 9] == list(range(10))
    assert [55*b.shape[1]*(b.shape[1]+1)//2 for b in boundary35.blocks()] == [825, 165]


def row(plan):
    n, anchor, contact, v = plan
    assert type(n) is int and 0 <= n <= 4
    assert type(anchor) is int and anchor in (-1, 0, 1)
    assert type(contact) is int and -10 < contact < 20
    # Equality of the conjugate coefficients on each plane slot makes the
    # polynomial an expression in real traces, including after rounding.
    assert len(v) == 7*3**n and all(type(t) is int and abs(t)<=10000 for t in v)
    assert max(map(abs, v)) == 10000
    V = np.array(v, dtype=np.int64).reshape((7,)+(3,)*n)
    for i in range(1, n+1):
        assert np.array_equal(V.take(1, axis=i), V.take(2, axis=i))
    if anchor == 0:
        assert n>=1 and contact==0
        return proved.exactrow((n, 4-n, 0), v, scale=10**14)
    assert n<4
    return delete35.row('T'*n+'D'*(4-n), anchor, contact, v)


def first_polynomial():
    # Independently specify the first direction as a + b(X+Y) + cXY,
    # where X and Y are the sums of a trace and its conjugate.
    return [(1030, -228, 32), (-4560, 1317, -308), (-4560, 1317, -308),
            (-8145, 2127, -460), (-8145, 2127, -460),
            (-10000, 2537, -439), (-3985, 786, -121)]


def interval(a):
    return (floor(a[0]*SCALE), ceil(a[1]*SCALE))


def residual():
    """Interpolate at centered traces -1 and -7/15, doubling the latter."""
    t = Q(-7, 15)
    value = lambda i, j: tuple(Q(y, two37.PREC) for y in two37.left_weight(i, j))
    u, left = value(4, 15), value(0, 1)
    plus, scaled = delete35.plus, delete35.scaled
    slope = Q(24, 5)
    k = scaled(plus(left, scaled(u, -1+slope*(1+t))), (1+t)**(-2))
    coeff = (plus(scaled(u, 1-slope*t), scaled(k, t*t)),
             plus(scaled(u, slope), scaled(k, -2*t)), k)
    maps = list(boundary35.observable_maps())
    return [interval(plus((Q(1), Q(1)), *[
        scaled(delete35.times(a, m[j]), -1) for a, m in zip(coeff, maps, strict=True)]))
        for j in range(7)]


def multiply(bounds, parts):
    """Accumulate directed integer bounds over one of the plane labels."""
    lo, hi = bounds
    p, q = (np.array(a, dtype=object) for a in zip(*parts))
    candidates = (lo*p, lo*q, hi*p, hi*q)
    return (np.minimum.reduce(candidates).sum(axis=-1),
            np.maximum.reduce(candidates).sum(axis=-1))


def first_bound(keys, x):
    """A second evaluation in centered moments, starting from ordered masses."""
    ix, sizes = proved.baseidx()
    assert all(96%int(t)==0 for t in sizes[:-1])
    w = [a*(96//int(m)) for a, m in zip(x[4735:6258], sizes[:-1], strict=True)]+[0]
    ordered = np.array(w, dtype=object)[ix].reshape((7,)*6)
    assert ordered.sum() == 96*x[keys['old', 'one']]
    D = residual()
    weights = multiply(multiply((ordered, ordered), D), D)
    maps = [[interval(a) for a in m] for m in boundary35.observable_maps()]
    # Twice the trace sum is 3+9z. Store four times each polynomial.
    V = np.zeros((7, 2, 2), dtype=object)
    for a, (p, q, r) in enumerate(first_polynomial()):
        V[a, 0, 0] = 4*p+12*q+9*r
        V[a, 1, 0] = V[a, 0, 1] = 18*q+27*r
        V[a, 1, 1] = 81*r
    total = 0
    for i, j in product(range(3), repeat=2):
        Z = sum(np.outer(V[:, k, l], V[:, i-k, j-l])
                for k, l in product(range(2), repeat=2)
                if 0<=i-k<=1 and 0<=j-l<=1)
        lo, hi = multiply(multiply(weights, maps[j]), maps[i])
        total += int(np.maximum(Z*lo, Z*hi).sum())
    return Q(total, 96*x[keys['old', 'one']]*SCALE**4*16*10000**2)


@lru_cache(None)
def plans():
    return read('squares38')


def checks(keys):
    profiles()
    proved.setkeys(keys)
    tests = plans()
    assert len(tests) == 113
    assert tests[0] == [2, -1, -2, [y for a, b, c in first_polynomial()
                                   for y in (a, b, b, b, c, c, b, c, c)]]
    rows = [row(p) for p in tests]
    assert len({tuple(sorted(r.items())) for r in rows}) == len(tests)
    r = rows[0]
    assert len(r) == 1473 and min(r.values()) == -99245819128 and max(r.values()) == 380941364891
    span = max(r.values())-min(r.values())
    for key, limit, radius in [('point37', '-0.00031325402', '0.0013047163'),
                               ('improved37', '-0.00031725277', '0.0013213712')]:
        x = read(key)
        unit = x[keys['old', 'one']]
        assert unit == sum(x[4735:6258]) > 0 and min(x) >= 0
        assert all(dot(a, x)<0 for a in rows)
        bound = Q(dot(r, x), unit*10**12)
        alternate = first_bound(keys, x)
        print(key, float(bound), float(alternate), float(bound-alternate))
        assert alternate < Q(limit) and bound < Q(limit)
        assert abs(bound-alternate) < Q(1, 10**12)
        assert -2*dot(r, x)>Q(radius)*unit*span
    print('All 113 plane squares reject both two-face witnesses PASS', flush=True)
    return rows


def append(state):
    assert len(state.rows)==170839
    rows = checks(state.k)
    state.rows.extend(rows)
    state.tags.extend(['square38']*len(rows))
    row, leaves = two37.supporting(state.k, 'early38')
    assert len(row)==1523 and leaves==[48, 121]
    state.rows.append(row)
    state.tags.append('early38')
    print('Marginal price with 113 plane squares PASS', flush=True)
    import hull38
    hull38.reject_bad()
    for tag, grid, size in [('net38', 3, 1540), ('fine38', 6, 18145),
                            ('full38', 6, 18145)]:
        g, groups = read('price'+tag)
        row, count = hull38.projected(state.k, groups, g)
        assert g==grid and count==size and len(row)==1523
        assert hull38.second(state.k, groups)==row
        state.rows.append(row)
        state.tags.append(tag)
        print('Continuous four-face price PASS on', count, 'control tuples in both sectors', flush=True)


if __name__ == '__main__':
    from check_path31 import Quick
    checks(Quick().k)
