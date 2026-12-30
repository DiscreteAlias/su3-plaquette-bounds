"""Prove positivity of a symmetric two-trace matrix on the whole square."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, factorial
import numpy as np
if not __debug__:
    raise SystemExit('Enable assertions.')
if __name__ == '__main__':
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))

import coef19
import cone36

PAIRS = tuple(combinations_with_replacement(range(4), 2))
PREC = 10**48
DEG = 37


def price_entries(data, n):
    """Coefficients of twice the price in x=(z+1)/2 and the exact weight."""
    assert len(data)==10
    T = ((1, 0, 0, 0), (-1, 2, 0, 0), (1, -4, 4, 0), (0, 0, 0, 1))
    out = {}
    for (i, j), m in zip(PAIRS, data):
        a = cone36.symmetric(m, n)
        for h, k in ((i, j), (j, i)):
            for s, v in enumerate(T[h]):
                for t, w in enumerate(T[k]):
                    if v*w:
                        key = (s%3, int(s==3), t%3, int(t==3))
                        out[key] = out.get(key, 0)+(v*w)*a
    return out


def detpoly(entries, n):
    """Expand the determinant by prefix rows and sets of distinct columns."""
    parts = {0:{(0, 0, 0, 0):1}}
    for i in range(n):
        new = {}
        for mask, poly in parts.items():
            for j in range(n):
                if mask>>j&1:
                    continue
                sign = (-1)**((mask>>(j+1)).bit_count())
                target = new.setdefault(mask|1<<j, {})
                for (a, b, c, d), m in entries.items():
                    v = sign*m[i, j]
                    if v:
                        for (u, w, s, t), r in poly.items():
                            key = (u+a, w+b, s+c, t+d)
                            target[key] = target.get(key, 0)+v*r
        parts = new
    basis = [(a, r) for r in range(n+1) for a in range(2*(n-r)+1)]
    ids = {k:i for i, k in enumerate(basis)}
    D = np.zeros((len(ids), len(ids)), dtype=object)
    for (a, r, b, s), v in parts[(1<<n)-1].items():
        D[ids[a, r], ids[b, s]] = v
    assert np.array_equal(D, D.T)
    return basis, D


@lru_cache(None)
def exact_c():
    T, e, s = coef19.sums(n=88)
    lo, hi = Q(T[0, 0], s), (T[0, 0]+e)/s
    assert 0<lo<=hi
    return lo, hi


@lru_cache(None)
def left_weight(i, g):
    arg = Q(48*i-16*g, 5*g)
    term = y=Q(1)
    for j in range(1, 91):
        term *= arg/j
        y += term
    e = abs(term*arg)/91/(1-abs(arg)/92)
    lo, hi = exact_c()
    assert y>e>0 or (y==1 and e==0)
    return int((y-e)*PREC//hi), int(-((e-y)*PREC//lo))


@lru_cache(None)
def bernstein(m):
    """Degree-elevate powers of the local variable with one integer scale."""
    return np.array([[comb(i, j)*factorial(j)*factorial(m-j) for i in range(m+1)]
                     for j in range(m+1)], dtype=object)


@lru_cache(None)
def series(r, g, n):
    lam = Q(48*r, 5*g)
    assert lam<n+2
    e = [Q(1)]
    for i in range(1, n+1):
        e.append(e[-1]*lam/i)
    tail = e[-1]*lam/(n+1)/(1-lam/(n+2))
    return e, tail


@lru_cache(maxsize=512)
def factors(n, i, g, degree):
    """Enclose x^a w(x)^r on [i/g,(i+1)/g] by two Bernstein polynomials."""
    l, h = left_weight(i, g)
    basis = [(a, r) for r in range(n+1) for a in range(2*(n-r)+1)]
    lo = np.zeros((len(basis), degree+1), dtype=object)
    hi = np.zeros_like(lo)
    for j, (a, r) in enumerate(basis):
        e, tail = series(r, g, degree-a)
        # Nonnegative Taylor coefficients and binomial expansion of x^a.
        u = l**r*PREC
        v = h**r*PREC
        den = PREC**r*g**a
        for k, t in enumerate(e):
            p = t.numerator
            q = t.denominator*den
            lo[j, k] = u*p//q
            hi[j, k] = -((-v*p)//q)
        hi[j, 0] += -((-tail.numerator*v)//(tail.denominator*den))
        if a:
            z = [comb(a, j)*i**(a-j) for j in range(a+1)]
            lo[j] = np.convolve(lo[j, :degree+1-a], z)
            hi[j] = np.convolve(hi[j, :degree+1-a], z)
    B = bernstein(degree)
    return lo@B, hi@B


def certify(data, n, degree=DEG, maxdepth=20):
    # Sylvester at the lower corner. A strictly positive determinant on
    # the connected square keeps every eigenvalue away from zero.
    entries = price_entries(data, n)
    for j in range(1, n+1):
        basis, D = detpoly(entries, j)
        L, H = left_weight(0, 1)
        assert sum(v*(L if v>=0 else H)**(r+s)*PREC**(2*j-r-s)
                   for (a, r), row in zip(basis, D) if not a
                   for (b, s), v in zip(basis, row) if not b)>0
    P, N = D.clip(min=0), D.clip(max=0)

    @lru_cache(maxsize=256)
    def premultiply(i, g):
        lo, hi = factors(n, i, g, degree)
        return lo.T@P, hi.T@N

    def prove(i, j, g):
        assert 0<=i<=j<g
        A, B = premultiply(i, g)
        u, v = factors(n, j, g, degree)
        bound = A@u+B@v
        if np.all(bound>0):
            return 1
        assert g<2**maxdepth, (i, j, g)
        return sum(prove(a, b, 2*g) for a in (2*i, 2*i+1) for b in (2*j, 2*j+1) if a<=b)
    return sum(prove(i, j, 4) for i in range(4) for j in range(i, 4))

@lru_cache(None)
def products():
    """Outward enclosures for all symmetrized products of the four functions."""
    from delete35 import times, plus, scaled
    w = cone36.coefficients()
    ans = []
    for r, s in PAIRS:
        for i in range(7):
            for j in range(7):
                lo, hi = scaled(plus(times(w[r][i], w[s][j]), times(w[s][i], w[r][j])), Q(1, 2))
                ans.append((int(lo*PREC//1), int(-((-hi)*PREC//1))))
    return np.array(ans, dtype=object).reshape(10, 7, 7, 2)


def projected(keys, groups):
    import boundary35, proved
    assert len(groups)==2
    proved.setkeys(keys)
    ix, n = proved.baseidx()
    assert all(96%int(size)==0 for size in n[:-1])
    lifted = np.zeros((10, 7, 7), dtype=object)
    leaves = []
    for price, U in zip(groups, boundary35.blocks(), strict=True):
        leaves.append(certify(price, U.shape[1]))
        lifted += U.astype(object)@np.array(price, dtype=object)@U.T
    lo, hi = products().transpose(3, 0, 1, 2).reshape(2, 10, 49)
    C = lifted.reshape(10, 49).T
    H = C.clip(min=0)@hi+C.clip(max=0)@lo
    assert np.array_equal(H, H.reshape(49, 7, 7).swapaxes(1, 2).reshape(49, 49))
    total = [0]*1524
    for a, slots in zip(H.ravel(), ix.reshape(2401, 49), strict=True):
        for j in slots:
            total[int(j)]+=a
    row = {4735+i:t for i, r in enumerate(total[:-1]) if (t:=proved.ceil(r, PREC*int(n[i])))}
    assert row and all(type(t) is int for t in row.values())
    return row, leaves


def second(keys, groups):
    """Rebuild the coefficient on each orbit using the two ordered plane slots."""
    import boundary35, proved
    from delete35 import times, plus
    proved.setkeys(keys)
    ix, n = proved.baseidx()
    w = cone36.coefficients()
    bounds = []
    for i in range(7):
        for j in range(7):
            table = []
            for a, b in PAIRS:
                low, high = plus(times(w[a][i], w[b][j]), times(w[a][j], w[b][i]))
                table.append((int((low*PREC/2)//1), int(-((-high*PREC/2)//1))))
            bounds.append(table)
    counts = np.unique(ix*2401+np.arange(len(ix))//49, return_counts=True)
    total = [0]*1523
    U = np.column_stack(boundary35.blocks()).tolist()
    def entry(a, b, l):
        return sum(U[a][i+shift]*U[b][j+shift]*v for group, shift in zip(groups, (0, 5))
                   for i, row in enumerate(group[l]) for j, v in enumerate(row))
    W = [[entry(a, b, l) for l in range(10)] for a in range(7)for b in range(7)]
    for label, count in zip(*counts):
        orb, slot = divmod(int(label), 2401)
        if orb!=1523:
            a, t = divmod(slot, 49)
            total[orb] += int(count)*sum(h*p[int(h>=0)] for h, p in zip(W[a], bounds[t]))
    result = {}
    for i, x in enumerate(total):
        a, b = divmod(x, PREC*int(n[i]))
        v = a+int(bool(b))
        if v:
            result[4735+i]=v
    return result


def reject_bad():
    # Positive definite at all corners and indefinite at the center.
    bad = [[[0, 0], [0, 0]] for _ in PAIRS]
    bad[0] = [[-1, 0], [0, 1]]
    bad[PAIRS.index((0, 2))][0][0] = 4
    try:
        certify(bad, 2, maxdepth=3)
    except AssertionError:
        return
    raise ArithmeticError('Accepted a negative midpoint')


def supporting(keys, tag):
    from graph19 import read
    groups = read('price'+tag)
    row, leaves = projected(keys, groups)
    assert second(keys, groups) == row
    return row, leaves


def first(keys):
    from graph19 import read
    from benchmark36 import dot
    reject_bad()
    row, leaves = supporting(keys, 'first37')
    assert len(row) == 1523 and leaves == [43, 31]
    unit = keys[('old', 'one')]
    for tag, radius in [('feasible35', Q('0.000544')), ('feasible36', Q('0.00002461'))]:
        x = read(tag)
        assert -dot(row, x) > radius*x[unit]*max(map(abs, row.values()))
    print('Continuous two-face price PASS on 43 and 31 rectangles up to interchange', flush=True)
    return row


def append(state):
    assert len(state.rows) == 170835
    state.rows.append(first(state.k))
    state.tags.append('first37')
    row, leaves = supporting(state.k, 'wider37')
    assert leaves == [58, 36] and len(row) == 1523
    from graph19 import read
    from benchmark36 import dot
    old = read('feasible36')
    assert -dot(row, old) > Q('0.00008938')*old[state.one]*max(map(abs, row.values()))
    state.rows.append(row)
    state.tags.append('wider37')
    print('Wider two-face price PASS on 58 and 36 rectangles up to interchange', flush=True)
    row, leaves = supporting(state.k, 'broad37')
    assert leaves == [54, 34] and len(row) == 1523
    assert -dot(row, old) > Q('0.00010421')*old[state.one]*max(map(abs, row.values()))
    state.rows.append(row)
    state.tags.append('broad37')
    print('Broad two-face price PASS on 54 and 34 rectangles up to interchange', flush=True)
    row, leaves = supporting(state.k, 'full37')
    assert leaves == [49, 94] and len(row) == 1523
    assert -dot(row, old) > Q('0.00029697')*old[state.one]*max(map(abs, row.values()))
    state.rows.append(row)
    state.tags.append('full37')
    print('Full refit two-face price PASS on 49 and 94 rectangles up to interchange', flush=True)


if __name__ == '__main__':
    from check_path31 import Quick
    first(Quick().k)
