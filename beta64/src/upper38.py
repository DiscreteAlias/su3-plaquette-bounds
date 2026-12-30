"""Prove feasibility by solving exactly for the last 55 matrix masses."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import floor
import numpy as np
if not __debug__:
    raise SystemExit('Enable assertions.')
import boundary35
import cone36
import hull38
import proved
import two37

P = 10**34
K = 10**25
D = 10**30


def center(low, high):
    v = floor(low*P)
    assert low <= high and high*P <= v+2
    return v+1


def determinant(A):
    """Twenty-four products of entries enclosed to within one integer unit."""
    y = 0
    for a, b, c, d in permutations(range(4)):
        v = [a, b, c, d]
        sign = (-1)**sum(i>j for m, i in enumerate(v) for j in v[m+1:])
        y += sign*A[0][a]*A[1][b]*A[2][c]*A[3][d]
    error = 96*(max(abs(x) for w in A for x in w)+1)**3
    return y-error, y+error


def cardinal(grid, knots):
    """Cramer's rule for each label row and each support row."""
    def site(i):
        t = Q(2*i-grid, grid)
        w = tuple(Q(z, two37.PREC) for z in two37.left_weight(i, grid))
        return [P, center(t, t), center(t*t, t*t), center(*w)]
    assert type(grid) is int and 3<=grid<=32
    assert len(knots)==4 and sorted(set(knots))==knots
    assert all(type(i) is int and 0<=i<=grid for i in knots)
    V = [site(i) for i in knots]
    den = determinant(V)
    assert den[0]>0
    def interp(w):
        parts = []
        for i in range(4):
            X = V.copy()
            X[i] = w
            num = determinant(X)
            q = [K*a//b for a in num for b in den]
            assert max(q)<=min(q)+1
            parts.append(min(q)+1)
        return parts
    co = list(zip(*cone36.coefficients()))
    labels = [interp([center(*x) for x in v]) for v in co]
    sites = [interp(site(i)) for i in range(grid+1)]
    return np.array(labels, dtype=object), np.array(sites, dtype=object)


def measured(keys, x, labels):
    """Directed error on the 55 cardinal products in ordered axial coordinates."""
    proved.setkeys(keys)
    ix, n = proved.baseidx()
    assert all(96%int(t)==0 for t in n[:-1])
    weight = [a*(96//int(t)) for a, t in zip(x[4735:6258], n[:-1], strict=True)]+[0]
    ordered = np.array(weight, dtype=object)[ix].reshape(49, 2401)
    assert all(type(t) is int and t>=0 for t in weight)
    assert ordered.sum()==96*x[keys['old', 'one']]
    net, e = hull38.net(labels, np.array(list(product(range(7), repeat=4))))
    M = (ordered@net).T.reshape(55, 7, 7)
    err = e*ordered.sum(axis=1).reshape(7, 7)
    return M, err


def noncardinal(grid, knots):
    ids = hull38.orbits(grid+1)
    return ids[~np.isin(ids, knots).all(axis=1)]


def positive(keys, x, data):
    grid, knots, masses = data
    assert len(masses)==2
    unit = x[keys['old', 'one']]
    assert unit>0
    labels, sites = cardinal(grid, knots)
    M, err = measured(keys, x, labels)
    ids = noncardinal(grid, knots)
    C, e = hull38.net(sites, ids)
    for block, group in zip(boundary35.blocks(), masses, strict=True):
        U = block.astype(object)
        n = U.shape[1]
        assert len(group)==len(ids)
        W = np.stack([cone36.symmetric(r, n) for r in group])
        for mat in W:
            hull38.positive(mat)
        T = (C.T@W.reshape(len(ids), -1)).reshape(55, n, n)
        R = D*(U.T@M@U)-96*unit*T
        E = D*(abs(U.T)@err@abs(U))+96*unit*e*abs(W).sum(axis=0)
        R[:, np.arange(n), np.arange(n)] -= E.sum(axis=1)
        for r in R:
            hull38.positive(r)
    return len(ids)+55


UPPER = Q('0.50248701648371')


def check(s):
    """Use the same rational point for the original system and the matrix extension."""
    import benchmark36 as bm
    from graph19 import read
    x = read('point38')
    tight, charge, score = bm.linear(s, x)
    assert tight==460 and min(x)>0
    assert charge==Q(12290304609827807432233557299911141963451,
                     30948500982134506872478105600000000000000)
    assert UPPER-Q(1, 10**14) < score < UPPER
    den, raw = read('raw38')
    assert den==raw[s.one]==2**104 and len(raw)==len(x)
    assert all(type(t) is int for t in raw) and sum(t<0 for t in raw)==17
    dist = max(abs(t*den-r*x[s.one]) for t, r in zip(x, raw, strict=True))
    assert dist*10**12<7*den*x[s.one]
    data = read('weights38')
    assert data[:2]==[7, [0, 2, 4, 7]]
    assert positive(s.k, x, data)==666
    # The old point has no such extension, even with the same proposed masses.
    try:
        positive(s.k, read('improved37'), data)
    except AssertionError:
        pass
    else:
        raise ArithmeticError('Accepted the excluded two-face point')
    print('Shared four-face point and 666 matrix masses PASS', flush=True)


def prices(s):
    import benchmark36 as bm
    from graph19 import read
    assert len(s.rows)==bm.COUNT+123
    x = read('point38')
    assert all(bm.dot(row, x)>0 for row in s.rows[bm.COUNT:])


def bracket(floors):
    import upper37
    a, b = floors['full37'], floors['full38']
    assert upper37.UPPER < b < UPPER
    assert UPPER-b==Q('0.00000174438246')
    assert b-upper37.UPPER==Q('0.00000048869360')
    assert UPPER-a==Q('0.00000235670955')
    print('0.50248527210125 < four-face minimum < 0.50248701648371 PASS', flush=True)
    print('0.00000048869360 < gain over two faces < 0.00000235670955 PASS', flush=True)
