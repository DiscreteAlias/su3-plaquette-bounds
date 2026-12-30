"""Joint numerical fit of the four plane faces. This search is not a certificate."""
import argparse
from itertools import product, combinations_with_replacement
from pathlib import Path
import sys
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36
import solve36
import boundary35
import cone36
import proved
import plane38
from price37 import CX, fun, t, delta, read

SUPPORT = Path(__file__).resolve().parent/'search'/'support38.npz'
PAIRS = np.triu_indices(4)
ORBITS = np.triu_indices(10)
MU = .12


def pair_products(F):
    """F has shape (number of samples, four faces, four functions)."""
    i, j = PAIRS
    a, b, c, d = F.transpose(1, 0, 2)
    u = .5*(a[:, i]*b[:, j]+a[:, j]*b[:, i])
    v = .5*(c[:, i]*d[:, j]+c[:, j]*d[:, i])
    l, r = ORBITS
    return .5*(u[:, l]*v[:, r]+v[:, l]*u[:, r])


def values(z):
    return pair_products(fun(z))


def grid(axis):
    u = np.array(list(combinations_with_replacement(axis, 2)))
    i, j = np.triu_indices(len(u))
    return np.hstack((u[i], u[j]))


def project(keys):
    """Retain all plane labels and aggregate the 117,649 ordered entries by orbit."""
    plane38.profiles()
    proved.setkeys(keys)
    ix, sizes = proved.baseidx()
    co = np.array([[float(a) for a, _ in row] for row in cone36.coefficients()])
    w = pair_products(co.T[np.array(list(product(range(7), repeat=4)))])
    table = np.zeros((49, 1524, 55))
    for j, lab in enumerate(ix.reshape(49, 2401)):
        np.add.at(table[j], lab, w)
    table = table[:, :-1, :]/sizes[:-1][None, :, None]
    full = table.reshape(7, 7, 1523, 55).transpose(3, 0, 1, 2)
    assert np.allclose(full, full.swapaxes(1, 2), rtol=1e-14, atol=1e-14)
    ans = []
    for p in boundary35.blocks():
        m = np.einsum('ai,bj,cabq->cijq', p, p, full, optimize=True)
        m[np.abs(m)<1e-16] = 0.
        ans.append(m)
    return ans


def flatten(m):
    i, j = np.triu_indices(m.shape[1])
    return m[:, i, j, :].reshape(-1, 1523)


def axes(mm):
    """The old witness enters only through a diagonal scaling."""
    x = read('improved37')
    mass = np.array(x[CX], float)/x[2889]
    w = pair_products(np.array([[[1., 0., 0., MU]]*4])).ravel()
    return [np.linalg.cholesky(np.einsum('c,cij->ij', w, m@mass)) for m in mm]


def basis(z, axis):
    b = fun(z)@np.linalg.inv(fun(axis))
    b[abs(b)<2.e-12] = 0.
    return b*(1+MU*fun(axis)[:, 3])[None, None, :]


def matching(mm, atoms, axis, *, norms=None):
    """An invertible change of the 55 rows makes many support columns sparse."""
    z0 = grid(axis)
    factor = np.prod(1+MU*fun(z0)[:, :, 3], axis=1)
    B = values(z0)/factor[:, None]
    Q = np.linalg.inv(B.T)
    fac = pair_products(basis(z0, axis)).diagonal()/factor
    E, D = [], []
    for m, (z, V), P in zip(mm, atoms, axes(mm), strict=True):
        n = V.shape[1]
        a, b = np.triu_indices(n)
        sc = 1./np.sqrt(np.diag(P@P.T))
        R = (sc[a]*sc[b])[None, :, None]
        k = n*(n+1)//2
        M = Q@flatten(m).reshape(55, -1)
        M = (M.reshape(55, k, -1)*R).reshape(55*k, -1)
        F = pair_products(basis(z, axis))/fac
        W = (F[:, :, None]*(V[:, a]*V[:, b]*sc[a]*sc[b])[:, None, :]).reshape(len(z), -1).T
        M[abs(M)<1e-10] = 0.
        row = np.maximum(.02, abs(M).max(axis=1))
        H = W/row[:, None]
        E.append(sp.csr_matrix(M/row[:, None]))
        length = abs(H).max(axis=0)
        if norms is not None:
            norms.append(length)
        D.append(sp.csr_matrix(-H/length))
    return sp.vstack(E, format='csr'), sp.block_diag(D, format='csr')


def load(path):
    with np.load(path, allow_pickle=False) as s:
        atoms = [[s[f'b{i}_{j}'] for j in range(2)] for i in range(2)]
        axis = s['axis']
    assert axis.shape == (4,) and np.all(np.diff(axis)>0)
    for (z, v), n in zip(atoms, (5, 2), strict=True):
        assert z.shape == (len(v), 4) and v.shape[1] == n
        assert np.max(abs(z))<=1 and np.isfinite(v).all()
    return atoms, axis


def check_map(keys):
    """Cross-check all 180 two-face projections and each numerical support column."""
    import price37
    mm = project(keys)
    atoms, axis = load(SUPPORT)
    E, D = matching(mm, atoms, axis)
    assert E.shape == (990, 1523) and D.shape == (990, 8383)
    B = values(grid(axis))/np.prod(1+MU*fun(grid(axis))[:, :, 3], axis=1)[:, None]
    Q = np.linalg.inv(B.T)
    start = col = 0
    for m, marginal, (z, v), P in zip(mm, price37.project(keys), atoms, axes(mm), strict=True):
        assert np.max(abs(m[ORBITS[1]==9]-marginal))<1.e-13
        n = v.shape[1]
        i, j = np.triu_indices(n)
        sc = np.diag(P@P.T)**(-.5)
        r = sc[i]*sc[j]
        size = 55*len(i)
        T = (Q@flatten(m).reshape(55, -1)).reshape(55, len(i), -1)
        T = (T*r[None, :, None]).reshape(size, -1)
        row = np.maximum(.02, abs(T).max(axis=1))
        assert np.max(abs(T/row[:, None]-E[start:start+size].toarray()))<1.e-8
        for k in range(0, len(z), 256):
            w = v[k:k+256]
            raw = values(z[k:k+256])[:, :, None]*(w[:, i]*w[:, j])[:, None, :]
            H = np.einsum('ab,ibk->iak', Q, raw)*r[None, None, :]
            H = H.reshape(len(w), -1).T/row[:, None]
            H /= abs(H).max(axis=0)
            block = D[start:start+size, col+k:col+k+len(w)]
            assert np.max(abs(block.toarray()+H)) < 1.e-8
        start += size
        col += len(v)
    print('Matching map PASS', E.shape, D.shape, flush=True)


def assemble(original, M, F):
    assert original.shape == (181404, 46052)
    E = sp.hstack([sp.csr_matrix((990, 4735)), M, sp.csr_matrix((990, 46052-6258))], format='csr')
    return sp.bmat([[original, None], [E, F]], format='csr')


def run(A, output, iterations=148, scale=1000.):
    print('Coupled problem', A.shape, A.nnz, flush=True)
    c = np.zeros(A.shape[1])
    c[2888] = scale
    low = np.zeros(A.shape[0])
    low[10570] = scale
    high = low.copy()
    high[10571:181404] = np.inf
    keep = np.unique(A.indices)
    idx = np.full(len(c), -1, dtype=np.int32)
    idx[keep] = np.arange(len(keep))
    h = solve36.solver(iterations)
    h.addCols(len(keep), c[keep], np.zeros(len(keep)), np.full(len(keep), np.inf), 0, [], [], [])
    h.addRows(A.shape[0], low, high, A.nnz, A.indptr[:-1], idx[A.indices], A.data)
    del A
    h.setOptionValue('presolve', 'on')
    h.presolve()
    child = solve36.solver(iterations)
    child.passModel(h.getPresolvedLp())
    child.run()
    print('Trial status', child.getModelStatus(), h.postsolve(child.getSolution()))
    sol = h.getSolution()
    x = np.zeros_like(c)
    x[keep] = np.asarray(sol.col_value)/scale
    r = np.asarray(sol.row_dual)/scale
    assert np.isfinite(x).all() and np.isfinite(r).all() and len(r)==182394
    with output.open('xb') as f:
        np.savez_compressed(f, x=x, row=r)
    print('Numerical trial score', float(t[0])+float(delta[0])*x[2888])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', nargs='?', type=Path)
    parser.add_argument('--check-map', action='store_true')
    parser.add_argument('--iterations', type=int, default=148)
    args = parser.parse_args()
    if args.check_map:
        from check_path31 import Quick
        check_map(Quick().k)
    elif not args.output or args.output.exists() or args.iterations<=0:
        parser.error('Specify a new output path and a positive iteration limit.')
    else:
        state = recover36.build()
        A = recover36.matrix(state)
        M, F = matching(project(state.k), *load(SUPPORT))
        del state
        run(assemble(A, M, F), args.output, args.iterations)
