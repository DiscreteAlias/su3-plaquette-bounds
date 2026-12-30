"""Recover a rational linear point and a simultaneous four-face representation."""
import argparse
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import lstsq
from scipy import sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36
import polish36
import correct37
import solve38
import upper38

SEARCH = Path(__file__).resolve().parent/'search'
GRID = 7
KNOTS = [0, 2, 4, 7]


def initial(keys, x):
    """Undo the scaling of the trial columns and group their rank-one masses."""
    support, axis = solve38.load(solve38.SUPPORT)
    norms = []
    solve38.matching(solve38.project(keys), support, axis, norms=norms)
    points = solve38.grid(np.linspace(-1., 1., GRID+1))
    sites = {tuple(p): i for i, p in enumerate(points)}
    start = 46052
    for (z, v), norm in zip(support, norms, strict=True):
        w = x[start:start+len(z)]/norm
        n = v.shape[1]
        weights = np.zeros((len(points), n, n))
        np.add.at(weights, [sites[tuple(t)] for t in z],
                  w[:, None, None]*(v[:, :, None]*v[:, None, :]))
        start += len(z)
        yield weights
    assert start == len(x)


def integers(W):
    return np.array([round(float(t)*upper38.D) for t in W.ravel()],
                    dtype=object).reshape(W.shape)


def relative_step(F, R, L):
    """Least-norm corrections L Y L^T in relative matrix coordinates."""
    n = L.shape[-1]
    i, j = np.triu_indices(n)
    J = L[:, i[:, None], i]*L[:, j[:, None], j]+L[:, i[:, None], j]*L[:, j[:, None], i]
    J /= np.sqrt(2+2*(i==j))
    A = (F.T[:, :, None, None]*J[None, :, :, :]).transpose(0, 2, 1, 3).reshape(55*len(i), -1)
    b = R[:, i, j].reshape(-1)
    sc = np.sqrt(np.sum(A*A, axis=1))
    d, _, rank, _ = lstsq(A/sc[:, None], b/sc, cond=1.e-15, lapack_driver='gelsy', overwrite_a=True)
    assert rank == len(b)
    Y = np.zeros_like(L)
    Y[:, i, j] = Y[:, j, i] = d.reshape(len(L), -1)/np.sqrt(1+(i!=j))
    return Y


def adjust(x, M, F, W):
    """Form the residual in integers before taking a numerical correction."""
    n = W.shape[1]
    U = upper38.boundary35.blocks()[int(n==2)].astype(object)
    rhs = upper38.D*(U.T@M@U)
    r = 96*x[2889]
    den = float(8*upper38.K**4)
    basis = np.array(F, dtype=float)/den
    W = (W+W.transpose(0, 2, 1))*.5
    for it in range(4):
        R = rhs-r*(F.T@integers(W).reshape(len(W), -1)).reshape(55, n, n)
        R = np.asarray(R, dtype=float)/(den*r*upper38.D)
        L = np.linalg.cholesky(W)
        Y = relative_step(basis, R, L)
        low = np.linalg.eigvalsh(Y).min()
        print('Step', it, n, abs(R).max(), low, flush=True)
        alpha = 1. if low>-.9 else -.85/low
        V = L@(np.eye(n)[None]+alpha*Y)@L.transpose(0, 2, 1)
        W = (V+V.transpose(0, 2, 1))*.5
        if it and low>-.001:
            break
    return W


def represent(keys, x, trial):
    labels, sites = upper38.cardinal(GRID, KNOTS)
    M, _ = upper38.measured(keys, x, labels)
    ids = upper38.hull38.orbits(GRID+1)
    F, _ = upper38.hull38.net(sites, ids)
    keep = ~np.isin(ids, KNOTS).all(axis=1)
    groups = []
    for W in initial(keys, trial):
        V = adjust(x, M, F, W)
        groups.append(integers(V[keep]).tolist())
    data = [GRID, KNOTS, groups]
    assert upper38.positive(keys, x, data)==len(ids)
    return data


def final_correction(s, y, factors, cols, N, v):
    """Check exact slacks and try a small adjustment in free coordinates."""
    from scipy.optimize import linprog
    from benchmark36 import dot
    ratios = [float(t).as_integer_ratio() for t in v]
    den = max(b for a, b in ratios)
    raw = [a*correct37.SCALE*den for a in y]
    for j, (a, b) in zip(cols, ratios, strict=True):
        raw[j] += a*(den//b)*y[s.one]
    z = recover36.substitute(raw, factors)
    if min(z)<=0:
        raise ArithmeticError('Nonpositive linear proposal')
    unit = z[s.one]
    slack = np.array([dot(r, z)/(unit*max(map(abs, r.values()))) for r in s.rows])
    failed = np.flatnonzero(slack<0)
    if not len(failed):
        return v
    # Use only free coordinates that can change a failed comparison.
    A = sp.vstack([sp.eye(len(z)), recover36.matrix(s)[10571:]], format='csr')
    b = np.r_[[t/unit for t in z], slack]*1.e18
    j = len(z)+failed
    C = (A[j]@N).toarray()
    sub = np.flatnonzero(np.abs(C).max(axis=0)>1.e-9)
    J = N[:, sub]
    chosen = np.flatnonzero((b>0.)&(b<1.e3))
    for _ in range(5):
        Z = A[chosen]@J
        keep = abs(Z).max(axis=1).toarray().ravel()*1.e4>b[chosen]
        M = sp.hstack([Z[keep], -Z[keep]], format='csr')
        H = np.hstack([C[:, sub], -C[:, sub]])
        result = linprog(np.ones(M.shape[1]), -M, b[chosen[keep]]*.85,
                         H, np.maximum(10., 1.1*abs(b[j])), method='highs-ds',
                         options={'primal_feasibility_tolerance':1.e-8})
        if not result.success:
            raise ArithmeticError(result.message)
        d = result.x[:len(sub)]-result.x[len(sub):]
        h = b+A@(J@d)
        off = np.flatnonzero((h<.05*b)&(b>0))
        if not len(off):
            fixed = v.copy()
            fixed[sub] += d*1.e-4
            return fixed
        chosen = np.union1d(chosen, off)
    raise ArithmeticError('No final correction found')


def point(s, trial, fresh=False):
    d, raw = polish36.dyadic(trial)
    assert raw[s.one]==d
    ids, factors, cols, N = recover36.basis(s)
    y = recover36.substitute(raw.copy(), factors)
    with np.load(SEARCH/'correction38.npz', allow_pickle=False) as data:
        assert np.array_equal(cols, data['cols'])
        if fresh:
            g = np.array([t/y[s.one] for t in y])
            v = correct(recover36.matrix(s), g, N, cols, ids, data['active'])
            v = final_correction(s, y, factors, cols, N, v)
        else:
            v = data['v']
    x = correct37.exact(s, y, factors, cols, v)
    return [d, raw], x


def entries(s, trial, fresh=False):
    raw, x = point(s, trial, fresh)
    masses = represent(s.k, x, trial)
    return dict(raw38=raw, point38=x, weights38=masses)


def correct(A, g, N, cols, ids, active):
    """Reimpose the signed equations and add violated comparisons on demand."""
    scale, floor = 1.e14, .0003
    B = A[10571:]
    E = sp.vstack([A[:10570], B[np.r_[ids[:-40], ids[-40::2]]]], format='csr')
    vals = B@g
    keep = np.ones(B.shape[0], bool)
    keep[ids] = False
    keep[active] = False
    cost = 1.+np.random.default_rng(37).uniform(0, .1, len(g))
    cost[2889] = 0.
    lo = np.r_[np.maximum(floor-g*scale, 0.), np.zeros(len(g))]
    hi = np.r_[np.full(len(g), np.inf), np.clip(g*scale-floor, 0., 1.e8)]
    hi[2889] = hi[len(g)+2889] = 0.
    for it in range(40):
        G = sp.vstack([E, B[active]], format='csr')
        M = sp.hstack([G, -G], format='csr')
        low = np.r_[np.zeros(E.shape[0]), floor-vals[active]*scale]
        high = np.r_[np.zeros(E.shape[0]), np.full(len(active), np.inf)]
        h = correct37.solver('on')
        h.addCols(len(lo), np.r_[cost, cost], lo, hi, 0, [], [], [])
        h.addRows(M.shape[0], low, high, M.nnz, M.indptr[:-1], M.indices, M.data)
        h.presolve()
        child = correct37.solver('off')
        child.passModel(h.getPresolvedLp())
        child.run()
        print('Proposed correction', it, child.getModelStatus(), h.postsolve(child.getSolution()))
        u = np.asarray(h.getSolution().col_value)
        v = (u[:len(g)]-u[len(g):])[cols]
        change = N@v
        err = vals+(B@change)/scale
        off = np.flatnonzero((err<5.e-19)&keep)
        print('Included', len(active), 'adding', len(off), flush=True)
        if not len(off):
            return v
        active = np.r_[active, off]
        keep[off] = False
        del h, child
    raise ArithmeticError('No numerical correction found')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--search', action='store_true', help='Repeat the active comparison search')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path.')
    with np.load(SEARCH/'trial38.npz', allow_pickle=False) as data:
        trial = data['x']
    result = entries(recover36.build(), trial, args.search)
    recover36.write(args.output, result)
