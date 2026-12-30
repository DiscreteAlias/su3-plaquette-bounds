"""Continuous prices on both pairs via endpoint Hermite interpolation."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import floor
import numpy as np

if not __debug__:
    raise SystemExit('Enable assertions.')
import boundary35
import cone36
import delete35
import plane38
import proved
import two37

P = 10**30
LAM = Q(24, 5)


def center(low, high):
    a = floor(low*P)
    assert low <= high and high*P <= a+2
    return a+1


def controls(g):
    """Integer centers. The error in each component is at most 1/P."""
    assert type(g) is int and 1<=g<=16
    def endpoint(j):
        a = Q(2*j-g, g)
        f = tuple(Q(v, two37.PREC) for v in two37.left_weight(j, g))
        return a, f
    def knot(j):
        a, f = endpoint(j)
        return [P, center(a, a), center(a*a, a*a), center(*f)]
    def tangent(i, j):
        a, f = endpoint(i)
        b, e = endpoint(j)
        h = LAM*(a-b)
        def length(y):
            assert y>1+h
            return (1-h*h/(2*(y-1-h)))/LAM
        l = length(f[0]/e[1])
        r = length(f[1]/e[0])
        assert 0<l<=r<a-b or a-b<l<=r<0
        z = center(a-r, a-l)
        v = sorted((a*a-2*a*l, a*a-2*a*r))
        w = delete35.times(f, (1-LAM*r, 1-LAM*l))
        return [P, z, center(*v), center(*w)]
    nodes = []
    for i in range(g):
        nodes.extend([knot(i), tangent(i, i+1), tangent(i+1, i)])
    nodes.append(knot(g))
    return np.array(nodes, dtype=object)


def orbits(n):
    pairs = list(combinations_with_replacement(range(n), 2))
    return np.array([a+b for a, b in combinations_with_replacement(pairs, 2)])


def net(nodes, ids):
    """Eight times P^4 times the symmetrized product, with an absolute error."""
    a, b, c, d = nodes[ids].transpose(1, 0, 2)
    i, j = np.triu_indices(4)
    left = a[:, i]*b[:, j]+a[:, j]*b[:, i]
    right = c[:, i]*d[:, j]+c[:, j]*d[:, i]
    i, j = np.triu_indices(10)
    values = left[:, i]*right[:, j]+left[:, j]*right[:, i]
    error = 32*(int(np.abs(nodes).max())+1)**3
    return values, error


def positive(M):
    """Fraction-free leading principal minors of an integer symmetric matrix."""
    d = 1
    n = len(M)
    assert np.array_equal(M, M.T)
    a = M.tolist()
    for k in range(n):
        e = a[k][k]
        assert type(e) is int and e>0
        for i in range(k+1, n):
            for j in range(i, n):
                t, r = divmod(e*a[i][j]-a[i][k]*a[k][j], d)
                assert r == 0
                a[i][j] = a[j][i] = t
        d = e


def certify(g, groups):
    assert len(groups)==2
    W = controls(g)
    ids = orbits(len(W))
    arr = []
    for price, n in zip(groups, (5, 2), strict=True):
        assert len(price)==55
        T = np.stack([cone36.symmetric(v, n) for v in price])
        arr.append(T)
    for a in range(0, len(ids), 256):
        C, e = net(W, ids[a:a+256])
        for T in arr:
            n = T.shape[1]
            Z = (C@T.reshape(55, -1)).reshape(-1, n, n)
            guard = e*np.abs(T).sum(axis=(0, 2))
            Z[:, np.arange(n), np.arange(n)] -= guard
            for A in Z:
                positive(A)
    return arr, len(ids)


def labels():
    return np.array([[center(*p) for p in row] for row in cone36.coefficients()], dtype=object).T


def projected(keys, groups, g):
    prices, count = certify(g, groups)
    proved.setkeys(keys)
    ix, n = proved.baseidx()
    U = boundary35.blocks()
    lift = sum(u.astype(object)@v@u.T for u, v in zip(U, prices, strict=True))
    M = lift.reshape(55, 49).T
    H, e = net(labels(), np.array(list(product(range(7), repeat=4))))
    A = M@H.T+e*np.abs(M).sum(axis=1)[:, None]
    tot = np.zeros(1524, dtype=object)
    np.add.at(tot, ix, A.ravel())
    row = {4735+i:t for i, r in enumerate(tot[:-1])
           if (t:=proved.ceil(r, 8*P**4*int(n[i])))}
    assert row and all(type(t) is int for t in row.values())
    return row, count


def second(keys, groups):
    """Expand each orbit over the 256 ordered monomials before contracting."""
    proved.setkeys(keys)
    ix, n = proved.baseidx()
    W = labels()
    e = 32*(int(np.abs(W).max())+1)**3
    U = np.column_stack(boundary35.blocks()).tolist()
    def entry(a, b, l):
        return sum(U[a][i+shift]*U[b][j+shift]*v for group, shift in zip(groups, (0, 5))
                   for i, row in enumerate(group[l]) for j, v in enumerate(row))
    coeff = np.array([[entry(a, b, l) for l in range(55)]
                      for a in range(7) for b in range(7)], dtype=object)
    p = list(plane38.PAIRS)
    table = np.zeros((49, 4, 4, 4, 4), dtype=object)
    for j, (a, b) in enumerate(plane38.ORBITS):
        for q, r in ((a, b), (b, a)):
            for u in (p[q], p[q][::-1]):
                for v in (p[r], p[r][::-1]):
                    table[:, u[0], u[1], v[0], v[1]] += coeff[:, j]
    for _ in range(4):
        table = np.tensordot(table, W, axes=(1, 1))
    data = table.reshape(49, 2401)+e*np.abs(coeff).sum(axis=1)[:, None]
    tot = [0]*1524
    for i, r in zip(ix.tolist(), data.ravel().tolist(), strict=True):
        tot[i] += r
    return {4735+i:v for i, r in enumerate(tot[:-1]) if (v:=-(-r//(8*P**4*int(n[i]))))}


def reject_bad():
    # All corners of the four-dimensional box pass, but its center fails.
    groups = [np.zeros((55, n, n), dtype=int) for n in (5, 2)]
    for V in groups:
        V[0] = np.eye(V.shape[1], dtype=int)
    groups[1][0, 0, 0] = -1
    k = plane38.ORBITS.index((0, plane38.PAIRS.index((0, 2))))
    groups[1][k, 0, 0] = 2
    try:
        certify(3, [v.tolist() for v in groups])
    except AssertionError:
        return
    raise ArithmeticError('Accepted a negative interior value')
