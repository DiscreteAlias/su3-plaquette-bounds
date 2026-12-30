"""Numerical joint refit for two opposite faces. Verify with exact certificates."""
from pathlib import Path
import argparse
import sys
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36
import solve36
from price37 import columns, flatten, grid, project, values, t, delta
from graph19 import read


def proposal(blocks, x, g, newton):
    """Choose trial rays. Neither their directions nor the old point bind a lower proof.

    Whiten the observables and each sector before projection. For a candidate
    residual multiplier u, minimize the regularized least squares problem
    separately over nonnegative masses and PSD matrices at grid pairs.
    Eigenvectors of the resulting matrices are possible atom directions.
    """
    loc = grid(g)
    H = values(loc)
    Q = np.linalg.inv(np.linalg.cholesky(H.T@H))
    H = H@Q.T
    basis, maps = [], []
    for m in blocks:
        L = np.linalg.cholesky(m[0]@x)
        P = np.linalg.inv(L)
        basis.append(L)
        maps.append(np.einsum('kc,ia,jb,cabv->kijv', Q, P, P, m, optimize=True).reshape(-1, len(x)))
    M = np.vstack(maps)
    s = np.clip(0.08*x, 8e-7, 2e-3) if newton else np.clip(0.06*x, 3e-6, 8e-4)

    def evaluate(u, eps, hessian=False):
        q = M.T@u
        y = np.maximum(0, x+s*s*q)
        f = q@y-.5*np.linalg.norm((y-x)/s)**2+eps*.5*(u@u)
        d = M@y+eps*u
        if hessian:
            m = M[:, y>0]*s[y>0]
            mat = m@m.T+eps*np.eye(len(M))
        vectors = []
        for a, b, n in [(0, 250, 5), (250, 290, 2)]:
            h = -(H@u[a:b].reshape(10, n*n)).reshape(-1, n, n)
            eig, U = np.linalg.eigh(h)
            S = eig.clip(0)
            C = ((U*S[:, None, :])@U.transpose(0, 2, 1)).reshape(-1, n*n)
            vectors.append(U)
            f += .5*(S.ravel()@S.ravel())
            d[a:b] -= (H.T@C).ravel()
            if hessian:
                # Divided differences of the positive-part function.
                gap = eig[:, :, None]-eig[:, None, :]
                side = (eig[:, :, None]+eig[:, None, :]>0).astype(float)
                dt = np.divide(S[:, :, None]-S[:, None, :], gap, out=side, where=abs(gap)>1e-28)
                v = np.einsum('ika,ilb->iabkl', U, U).reshape(len(H), n*n, -1)
                block = (v.transpose(0, 2, 1)*dt.reshape(len(H), 1, -1))@v
                prod = np.einsum('ia,ib->abi', H, H).reshape(100, -1)@block.reshape(len(H), -1)
                mat[a:b, a:b] += prod.reshape(10, 10, n*n, n*n).transpose(0, 2, 1, 3).reshape(b-a, b-a)
        if hessian:
            return f, d, mat, vectors
        return f, d, vectors

    u = np.zeros(len(M))
    if newton:
        for eps in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13]:
            for _ in range(32):
                f, d, mat, vec = evaluate(u, eps, True)
                if np.linalg.norm(d)<1e-8:
                    break
                du = np.linalg.solve(mat, d)
                alpha = 1.
                while alpha>1e-8:
                    if evaluate(u-alpha*du, eps)[0]<f-1e-3*alpha*(d@du):
                        break
                    alpha *= .5
                if alpha<=1e-8:
                    break
                u -= alpha*du
    else:
        opt = minimize(lambda v: evaluate(v, 1e-9)[:2], u, jac=True, method='L-BFGS-B',
                       options=dict(maxiter=600, gtol=1e-15, ftol=1e-15, maxcor=32))
        vec = evaluate(opt.x, 1e-9)[2]
    result = []
    for L, U in zip(basis, vec, strict=True):
        raw = (L@U).transpose(0, 2, 1).reshape(-1, len(L))
        result.append((np.repeat(loc, len(L), axis=0), raw/abs(raw).max(axis=1)[:, None]))
    return result


def directions(blocks):
    vector = read('feasible36')
    x = (np.array(vector, dtype=float)/vector[2889])[4735:6258]
    a, b = proposal(blocks, x, 17, False), proposal(blocks, x, 21, True)
    rng = np.random.default_rng(37)
    angles = np.arange(20)*np.pi/20
    V = np.stack([np.cos(angles), np.sin(angles)], axis=1)
    result = []
    for i, m in enumerate(blocks):
        L = np.linalg.cholesky(m[0]@x)
        if i == 0:
            loc = rng.uniform(-1., 1., (500, 2))
            raw = np.r_[rng.normal(size=(400, 5))@L.T, rng.normal(size=(100, 5))]
        else:
            loc = np.repeat(grid(21), len(V), axis=0)
            raw = np.tile(V@L.T, (len(grid(21)), 1))
        extra = (loc, raw/abs(raw).max(axis=1)[:, None])
        result.append([np.vstack(triple) for triple in zip(a[i], b[i], extra, strict=True)])
    return result


def matching(blocks, atoms):
    M = np.vstack([flatten(m) for m in blocks])
    E = sp.hstack([sp.csr_matrix((len(M), 4735)), sp.csr_matrix(M),
                   sp.csr_matrix((len(M), 46052-6258))], format='csr')
    pair = []
    for loc, V in atoms:
        T = columns(loc, V)
        pair.append(-T.T/np.max(abs(T), axis=1))
    F = sp.block_diag(pair, format='csr')
    assert E.shape == (180, 46052) and F.shape == (180, 7808)
    return E, F


def run(original, blocks, atoms, path, iterations=138):
    E, F = matching(blocks, atoms)
    assert original.shape == (181404, 46052)
    A = sp.bmat([[original, None], [E, F]], format='csr')
    scale = 1400.
    c = np.zeros(A.shape[1])
    c[2888] = scale
    low = np.zeros(A.shape[0])
    low[10570] = scale
    high = low.copy()
    high[10571:original.shape[0]] = np.inf
    keep = np.unique(A.indices)
    idx = np.full(len(c), -1, dtype=int)
    idx[keep] = np.arange(len(keep))
    h = solve36.solver(iterations)
    h.addCols(len(keep), c[keep], np.zeros(len(keep)), np.full(len(keep), np.inf),
              0, [], [], [])
    h.addRows(A.shape[0], low, high, A.nnz, A.indptr[:-1],
              np.asarray(idx[A.indices], np.int32), A.data)
    del A
    h.setOptionValue('presolve', 'on')
    h.presolve()
    child = solve36.solver(iterations)
    child.passModel(h.getPresolvedLp())
    child.run()
    print('Numerical status', child.getModelStatus(), h.postsolve(child.getSolution()))
    solution = h.getSolution()
    x = np.zeros_like(c)
    x[keep] = np.array(solution.col_value)/scale
    row = np.asarray(solution.row_dual)/scale
    assert np.isfinite(x).all() and np.isfinite(row).all()
    assert len(row) == 181584 and abs(x[2889]-1)<1e-6
    with open(path, 'xb') as stream:
        np.savez_compressed(stream, x=x, row=row,
                            **{f'b{i}_{j}': v for i, group in enumerate(atoms)
                               for j, v in enumerate(group)})
    print('Trial score', float(t[0])+float(delta[0])*x[2888])
    print('Matching error', max(abs(E@x[:46052]+F@x[46052:])))


def load(path):
    with np.load(path, allow_pickle=False) as a:
        return a['x'], a['row'], [[a[f'b{k}_0'], a[f'b{k}_1']] for k in (0, 1)]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--trial', type=Path, help='Reuse directions from an earlier .npz')
    parser.add_argument('--iterations', type=int, default=138)
    args = parser.parse_args()
    if args.output.exists() or args.iterations <= 0:
        raise SystemExit('Choose a new output file and a positive iteration limit.')
    state = recover36.build()
    model = recover36.matrix(state)
    maps = project(state.k)
    del state
    candidates = directions(maps) if args.trial is None else load(args.trial)[2]
    run(model, maps, candidates, args.output, args.iterations)
