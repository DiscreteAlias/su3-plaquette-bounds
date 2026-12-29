"""Optional simultaneous one-face search. Only the certificate check is exact."""
from pathlib import Path
import sys
import argparse
import numpy as np
from scipy.optimize import minimize
from scipy.optimize._highspy._core import _Highs as Highs
import scipy.sparse as sp
sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36

from graph19 import read
import proved
import cone36
import boundary35


def project(keys):
    """Map the 1523 masses to four matrices in each symmetry sector."""
    proved.setkeys(keys)
    ix, n = proved.baseidx()
    slot = np.arange(7**6)//343
    counts = np.bincount(slot*1524+ix, minlength=343*1524)
    slices = counts.reshape(7, 7, 7, 1524)[:, :, :, :-1]/n[:-1]
    co = np.array([[float(a) for a, b in row] for row in cone36.coefficients()])
    full = np.einsum('abiq,ci->cabq', slices, co)
    assert np.allclose(full, full.swapaxes(1, 2))
    return [np.einsum('ai,bj,cabq->cijq', p, p, full, optimize=True)
            for p in boundary35.blocks()]


def polynomial():
    lo, hi, coefficients, _ = boundary35.enclosure()
    return np.array(list(map(float, coefficients)))/float((lo+hi)/2)


def functions(z):
    poly = polynomial()
    return np.stack([np.ones_like(z), z, z*z, np.polynomial.polynomial.polyval(z, poly)],
                    axis=-1)


def even_rays(X):
    """Find candidate even atoms by projecting matrices onto the PSD cone."""
    grid = np.linspace(-1., 1., 48)
    n = X.shape[1]
    P = np.linalg.inv(np.linalg.cholesky(X[0]))
    target = P@X@P.T
    H = functions(grid)
    Y = np.linalg.inv(np.linalg.cholesky(H.T@H))
    H = H@Y.T
    T = (Y@target.reshape(4, -1)).reshape(target.shape)

    def projection(u):
        v = (H@u.reshape(4, -1)).reshape(len(H), n, n)
        w, q = np.linalg.eigh(v)
        return (q*w.clip(0)[:, None, :])@q.transpose(0, 2, 1)

    def objective(u):
        mat = projection(u)
        grad = H.T@mat.reshape(len(H), -1)-T.reshape(4, -1)
        return .5*(mat**2).sum()-u@T.ravel(), grad.ravel()

    res = minimize(objective, T.ravel(), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=200, gtol=1e-13, ftol=1e-16))
    _, eigvecs = np.linalg.eigh(projection(res.x))
    U = (np.linalg.inv(P)@eigvecs).transpose(0, 2, 1).reshape(-1, n)
    # Augment the initial span. Every atom weight is a variable in the LP.
    rng = np.random.default_rng(55)
    extra = rng.normal(size=(768, n))@np.linalg.inv(P).T
    z = np.r_[np.repeat(grid, n), rng.uniform(-1., 1., len(extra))]
    return z, np.vstack([U, extra]), np.vstack([U, extra[:60]])


def directions(blocks):
    x = np.array([v/2**100 for v in read('search35')])[4735:6258]
    even = even_rays(blocks[0]@x)
    angles = np.arange(112)*np.pi/112
    V = np.stack([np.cos(angles), np.sin(angles)], axis=-1)
    V = V@np.linalg.cholesky(blocks[1][0]@x).T
    odd = np.repeat(np.linspace(-1., 1., 81), len(V)), np.tile(V, (81, 1)), V
    return [(z, U/np.max(abs(U), axis=1, keepdims=True),
             R/np.max(abs(R), axis=1, keepdims=True)) for z, U, R in (even, odd)]


def constraints(M, z, U, R):
    """The three low moments, W, and the two-sided polynomial matching residual."""
    i, j = np.triu_indices(len(M[0]))
    m = len(i)
    A = np.zeros((5*m, 46052))
    A[:4*m, 4735:6258] = M[:, i, j, :].reshape(4*m, -1)
    B = np.zeros((5*m, len(z)+2*len(R)))
    f = functions(z)
    V = U[:, i]*U[:, j]
    B[:3*m, :len(z)] = -np.einsum('aj,ak->jka', f[:, :3], V).reshape(3*m, -1)
    B[4*m:, :len(z)] = -(f[:, 3, None]*U[:, i]*U[:, j]).T
    B[:, :len(z)] /= np.maximum(1., f[:, 3])
    D = (R[:, i]*R[:, j]).T
    delta = float(cone36.constants()[0])
    for k, sign in enumerate([1., -1.]):
        end = len(z)+(k+1)*len(R)
        B[3*m:4*m, end-len(R):end] = -D
        B[4*m:, end-len(R):end] = (1.+sign*delta)*D
    return A, B


def solver(iterations):
    h = Highs()
    options = dict(solver='ipm', presolve='off', run_crossover='off', threads=1,
                   ipm_optimality_tolerance=8e-9, ipm_iteration_limit=iterations,
                   small_matrix_value=1.001e-12)
    for k, v in options.items():
        h.setOptionValue(k, v)
    return h


def run(original, blocks, atoms, path, iterations=128):
    pairs = [constraints(m, *a) for m, a in zip(blocks, atoms, strict=True)]
    E = sp.csr_matrix(np.vstack([a for a, b in pairs]))
    F = sp.block_diag([sp.csr_matrix(b) for a, b in pairs], format='csr')
    assert original.shape == (181404, 46052) and E.shape == (90, 46052)
    A = sp.bmat([[original[np.arange(original.shape[0])], None], [E, F]], format='csr')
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
    h = solver(iterations)
    h.addCols(len(keep), c[keep], np.zeros(len(keep)), np.full(len(keep), np.inf),
              0, [], [], [])
    h.addRows(A.shape[0], low, high, A.nnz, A.indptr[:-1],
              np.asarray(idx[A.indices], np.int32), A.data)
    del A
    h.setOptionValue('presolve', 'on')
    h.presolve()
    child = solver(iterations)
    child.passModel(h.getPresolvedLp())
    child.run()
    print('Numerical status', child.getModelStatus(), h.postsolve(child.getSolution()))
    solution = h.getSolution()
    x = np.zeros_like(c)
    x[keep] = np.array(solution.col_value)/scale
    row = np.asarray(solution.row_dual)/scale
    assert np.isfinite(x).all() and np.isfinite(row).all()
    assert len(row) == 181494 and abs(x[2889]-1) < 1e-6
    with open(path, 'xb') as stream:
        np.savez(stream, x=x, row=row,
                 **{f'block{k}_{j}': v for k, group in enumerate(atoms)
                    for j, v in enumerate(group)})
    print('Saved trial and search prices', path, flush=True)


def load(path):
    with np.load(path, allow_pickle=False) as a:
        atoms = [[a[f'block{k}_{j}'] for j in range(3)] for k in range(2)]
        return a['x'], a['row'], atoms


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='Fresh .npz path for the numerical search')
    parser.add_argument('--iterations', type=int, default=128)
    args = parser.parse_args()
    if args.output.exists() or args.iterations <= 0:
        raise SystemExit('Choose a new output file and a positive iteration limit.')
    state = recover36.build()
    model = recover36.matrix(state)
    maps = project(state.k)
    del state
    run(model, maps, directions(maps), args.output, args.iterations)
