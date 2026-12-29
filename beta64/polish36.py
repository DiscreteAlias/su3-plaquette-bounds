"""Search for continuum prices and exact witnesses after the joint LP search."""
import argparse
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize_scalar
sys.path.insert(0, str(Path(__file__).resolve().parent))
import solve36
import recover36
import cone36
import benchmark36
import refit
import verify24, verify27

K = 10**21
COORD = slice(4735, 6258)


def matrix_price(x, n):
    """Each off-diagonal is used twice by the trace pairing."""
    i, j = np.triu_indices(n)
    a = np.zeros((5, n, n))
    a[:, i, j] = x.reshape(5, -1)/(1+(i != j))
    a[:, j, i] = a[:, i, j]
    return a


def test_vectors(Y, count):
    """Numerical separation only. Exact acceptance needs every interval."""
    n = len(Y[0])
    a, b, c, w, h = Y
    g = np.linspace(-1., 1., count+1)
    coeff = solve36.polynomial()
    values = np.column_stack([np.ones_like(g), g, g*g,
                              np.polynomial.polynomial.polyval(g, coeff)])
    V = values@Y[[0, 1, 2, 4]].reshape(4, -1)
    f = np.linalg.eigvalsh(V.reshape(-1, n, n))[:, 0]

    def lowest(z):
        return np.linalg.eigvalsh(a+z*b+z*z*c+np.polynomial.polynomial.polyval(z, coeff)*h)[0]

    ids = np.where((f[1:-1] <= f[:-2]) & (f[1:-1] <= f[2:]))[0]+1
    args = [-1., 1.]
    for j in ids[np.argsort(f[ids])[:10]]:
        result = minimize_scalar(lowest, method='bounded', bounds=(g[j-1], g[j+1]),
                                 options=dict(xatol=1e-14))
        args.append(result.x)

    def tests(C, t):
        m, v = np.linalg.eigh(C)
        i, j = np.triu_indices(n)
        for k in range(n):
            yield m[k], np.outer(t, v[i, k]*v[j, k]).ravel()

    pol, sign = [], []
    for z in args:
        p = np.polynomial.polynomial.polyval(z, coeff)
        pol.extend(tests(a+z*b+z*z*c+p*h, (1., z, z*z, 0., p)))
    for s in (1., -1.):
        e = 1.+s*float(cone36.constants()[0])
        sign.extend(tests(w-e*h, (0., 0., 0., 1., -e)))
    return pol, sign


def certified(Y, margin=1e-14):
    """Add only diagonal margins and require exact PSD after rounding."""
    if not np.any(Y):
        return np.zeros(Y.shape, dtype=int).tolist()
    tests = test_vectors(Y, 4096)
    changes = [max(0., -min(v for v, d in group)) for group in tests]
    for attempt in range(13):
        W = Y.copy()
        for j, k in enumerate((0, 3)):
            W[k] += (changes[j]+margin*10**attempt)*np.eye(len(W[0]))
        z = np.array([round(float(a)*K) for a in W.ravel()], dtype=object)
        group = z.reshape(W.shape).tolist()
        try:
            cone36.validate(group, len(Y[0]))
            return group
        except AssertionError:
            continue
    raise ArithmeticError('Cannot verify the price over the full interval')


def initial_odd():
    t = np.linspace(0., np.pi, 12, endpoint=False)
    E = np.stack([np.cos(t)**2, np.cos(t)*np.sin(t), np.sin(t)**2], axis=1)
    coeff = solve36.polynomial()
    columns = [[1., z, z*z, 0., np.polynomial.polynomial.polyval(z, coeff)]
               for z in np.linspace(-1., 1., 13)]
    for sign in (-1., 1.):
        columns.append([0., 0., 0., 1., -(1.+sign*float(cone36.constants()[0]))])
    return np.einsum('ia,jb->ijab', columns, E).reshape(-1, 15)


def exchange(H, b, cost, bounds, steps=60, tol=1e-8):
    """Refresh the odd matrix price against all continuous eigenvector tests."""
    D = initial_odd()
    x = None
    for it in range(steps):
        DD = D/np.max(abs(D), axis=1)[:, None]
        A = np.vstack((H, np.pad(-DD, ((0, 0), (0, len(cost)-15)))))
        res = linprog(cost, A_ub=A, b_ub=np.r_[b, np.zeros(len(D))], bounds=bounds,
                      method='highs-ds', options={'presolve': False,
                      'primal_feasibility_tolerance': 1e-9, 'dual_feasibility_tolerance': 1e-9})
        if not res.success:
            if x is None:
                raise ArithmeticError(res.message)
            break
        x = res.x
        pol, sign = test_vectors(matrix_price(x[:15], 2), 1024)
        extra = [d for v, d in pol+sign if v < -tol*max(abs(d))]
        if not extra:
            break
        D = np.vstack([D, *extra])
    print('Continuous price search', it+1, 'passes')
    return x


def odd_map(blocks):
    i, j = np.triu_indices(2)
    V = blocks[1][:, i, j, :].reshape(-1, 1523)
    return np.vstack([V, np.zeros((3, 1523))])


def input_separator(blocks):
    """Optional price search for the earlier benchmark only."""
    from graph19 import read
    M = odd_map(blocks)
    x = np.array([v/2**100 for v in read('search35')])[COORD]
    H = np.vstack([M.T, -M.T])
    opt = exchange(H, np.ones(len(H)), M@x, (-100., 100.), tol=3e-9)
    return [np.zeros((5, 5, 5), dtype=int).tolist(), certified(matrix_price(opt, 2), 1e-12)]


def polish(A, blocks, prices, threshold=1e-7, scale=1e5):
    """Tune a certificate after the unrestricted solve. The numerical
    trial is untouched. A zero price is permitted on the even sector."""
    p = np.maximum(0., prices[:A.shape[0]]).copy()
    p[:10571] = prices[:10571]
    E = A[:, COORD]
    pure = np.diff(E.indptr) == np.diff(A.indptr)
    ids = np.flatnonzero(pure & (p >= threshold))
    assert len(ids) and ids.min() > 10570
    p[ids] = 0.
    budget = -(E.T@p)
    M = odd_map(blocks)
    H = np.column_stack([M.T, E[ids].toarray().T, -np.ones(M.shape[1])])
    cost = np.zeros(H.shape[1])
    cost[-1] = 1.
    bounds = [(-100.*scale, 100.*scale)]*15+[(0., None)]*len(ids)+[(-.1*scale, None)]
    w = exchange(H, budget*scale, cost, bounds)/scale
    p[ids] = w[15:-1]
    print('Released local prices for final polishing', len(ids))
    return p, [np.zeros((5, 5, 5)), matrix_price(w[:15], 2)]


def lower(s, A, blocks, prices, mode):
    if mode == 'exchange':
        p, Y = polish(A, blocks, prices)
    else:
        p = prices[:A.shape[0]]
        Y = [matrix_price(prices[-90:-15], 5), matrix_price(prices[-15:], 2)]
    groups = [certified(g) for g in Y]
    row, leaves = benchmark36.price(s.k, groups)
    weights = [int(round(v*refit.UNIT)) if i < 10571 else max(0, int(round(v*refit.UNIT)))
               for i, v in enumerate(p)]
    assert refit.UNIT % K == 0
    weights.append(max(map(abs, row.values()))*(refit.UNIT//K))
    # Compress the dual of the lift into one valid observable comparison.
    from copy import copy
    v = copy(s)
    v.rows = s.rows+[row]
    v.tags = s.tags+['measure36']
    refit.repair(v, weights)
    y = verify24.pair_price(v, 'measure36', weights)
    assert y == verify27.pair_weights(v, 'measure36', weights)
    print('Verified price on', leaves, 'terminal intervals')
    return groups, weights


def support(atoms):
    """Round candidate directions to rationals. The exact checker
    encloses every coefficient of the resulting square matching system."""
    z, U, R = atoms
    scale = 10**10
    U = U/np.max(abs(U), axis=1)[:, None]
    t = np.rint(z*scale).astype(np.int64)
    v = np.rint(U*scale).astype(np.int64)
    V = v/scale
    i, j = np.triu_indices(V.shape[1])
    A = np.einsum('na,nb->abn', solve36.functions(t/scale), V[:, i]*V[:, j])
    return scale, t, v, A.reshape(-1, len(t))


def extension(keys, point, unit, blocks, atoms, k):
    scale, z, v, A = support(atoms[k])
    m = blocks[k]@np.array([t/unit for t in point[COORD]])
    i, j = np.triu_indices(m.shape[1])
    b = m[:, i, j].ravel()
    row = 1/np.maximum(1e-6, abs(b))
    col = 1/np.linalg.norm(A*row[:, None], axis=0)
    for seed in range(10, 20):
        c = 1.+np.random.default_rng(seed).random(len(z))
        sol = linprog(c, A_eq=A*row[:, None]*col[None, :], b_eq=b*row, method='highs-ds',
                      options=dict(primal_feasibility_tolerance=1e-10,
                                   dual_feasibility_tolerance=1e-10, presolve=True))
        if not sol.success:
            break
        ids = np.where(sol.x > 0.)[0]
        if len(ids) != len(b):
            continue
        B = A[:, ids]
        Y = np.linalg.inv(B)
        w = np.linalg.solve(B, b)
        if min(w) <= 0:
            continue
        den = 10**32
        data = [scale, [[int(z[i]), v[i].tolist()] for i in ids], den,
                [int(t*den) for t in w], [[int(t*den) for t in r] for r in Y]]
        try:
            cone36.representation(keys, point, unit, k, data)
            return data
        except AssertionError:
            continue
    raise ArithmeticError('No certified atomic basis found')


def dyadic(x):
    assert len(x) >= 46052 and np.isfinite(x).all()
    raw = [float(v).as_integer_ratio() for v in x[:46052]]
    unit = max(b for a, b in raw)
    return unit, [a*(unit//b) for a, b in raw]


def upper(s, A, blocks, atoms, x):
    unit, raw = dyadic(x)
    start = raw.copy()
    start[s.one] = unit
    point = recover36.recover(s, A, start)
    data = [extension(s.k, point, point[s.one], blocks, atoms, k) for k in range(2)]
    return [unit, raw], point, data


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('trial', type=Path, help='Numerical .npz saved by solve36.py')
    parser.add_argument('output', type=Path, help='A new .zip file')
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit('Choose an unused output path')
    x, prices, atoms = solve36.load(args.trial)
    state = recover36.build()
    A = recover36.matrix(state)
    blocks = solve36.project(state.k)
    trial, point, support_data = upper(state, A, blocks, atoms, x)
    direct, first = lower(state, A, blocks, prices, 'direct')
    exchange_price, second = lower(state, A, blocks, prices, 'exchange')
    # The second checkpoint appends both valid comparisons in order.
    # It spends nothing on the first one.
    entries = dict(search36=trial, feasible36=point, atoms36=support_data,
                   directprice36=direct, dualdirect36=first, price36=exchange_price,
                   dualmeasure36=second[:-1]+[0, second[-1]])
    recover36.write(args.output, entries)
