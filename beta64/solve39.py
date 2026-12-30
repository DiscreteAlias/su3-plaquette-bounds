"""Refit all earlier variables with the real plane moments and 38 phase entries."""
import argparse
from pathlib import Path
import sys
import numpy as np
import scipy.sparse as sp
import scipy.linalg as la

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36
import solve36
import solve38 as plane
import solution36
import two37
import plane38
import trace39
from price37 import CX, fun, t, delta
from complex39 import a,b,c,d,feature,full,take,limit

SUPPORT = Path(__file__).resolve().parent/'search'/'support39.npz'


def load(path=SUPPORT):
    with np.load(path,allow_pickle=False) as f:
        z,t,V=(f[key] for key in ('z','im','v'))
    assert z.shape==t.shape==(10297,4) and V.shape==(len(z),7)
    assert abs(z).max()<=1 and abs(z*3.5+3.5-np.rint(z*3.5+3.5)).max()<1.e-12
    low,high=limit(z)
    assert np.min(abs(t)-low)>-1.e-12 and np.min(high-abs(t))>-1.e-12
    return z,t,V


def axis():
    return np.linspace(-1.,1.,8)[[0,2,4,7]]


def matching(m,atoms):
    axis0=axis()
    z,v,V=atoms
    Q=la.block_diag(la.inv(plane.values(plane.grid(axis0)).T/np.prod(1+plane.MU*fun(plane.grid(axis0))[:,:,3],axis=1)[None,:]),np.eye(3))
    # Positive weights and an invertible cardinal map on the 55 real products.
    M=take((Q@m.reshape(58,-1)).reshape(m.shape))
    F=feature(z,v)@Q.T
    F[abs(F)<1e-11]=0.
    G=V[:,a]*V[:,b]
    H=V[:,c]*V[:,d]
    W=np.hstack([(F[:,:56,None]*G[:,None,:]).reshape(len(z),-1),(F[:,56:,None]*H[:,None,:]).reshape(len(z),-1)]).T
    M[abs(M)<1e-11]=0.
    row=np.maximum(.00001,abs(M).max(axis=1))
    W/=row[:,None]
    norm=abs(W).max(axis=0)
    print('matching',len(z),M.shape,np.count_nonzero(M),np.count_nonzero(W),row.min(),row.max(),norm.min(),norm.max(),flush=True)
    return sp.csr_matrix(M/row[:,None]),sp.csr_matrix(-W/norm),norm


def check_map(keys):
    z,t,V=load()
    m=full(keys)
    M,F,n=matching(m,(z,t,V))
    # Reconstruct the individual product weights before the change of basis.
    h=fun(z)[:,:,3]
    v=np.stack([t*t,t,z*t],axis=2)
    B=np.hstack([plane.values(z),.25*np.einsum('ij,ijk->ik',1/h,v)*h.prod(axis=1)[:,None]])
    print("Maximum absolute error on unscaled features",abs(B-feature(z,t)).max())
    assert np.max(abs(B-feature(z,t))/(1+abs(B)))<1.e-12
    assert np.all(n>0)
    assert M.shape==(1028,1523) and F.shape==(1028,10297)
    A=plane.grid(axis())
    G=plane.values(A).T/np.prod(1+plane.MU*fun(A)[:,:,3],axis=1)
    Q=la.block_diag(la.inv(G),np.eye(3))
    T=take(np.einsum('ij,jabk->iabk',Q,m))
    r=np.maximum(.00001,abs(T).max(axis=1))
    assert np.max(abs(T/r[:,None]-M.toarray()))<3.e-6
    for i in range(0,len(z),160):
        p=V[i:i+160]
        H=(B[i:i+160]@Q.T)
        H[abs(H)<1.e-11]=0.
        C=np.einsum('it,ia,ib->tabi',H,p,p)
        L=take(C)/r[:,None]
        L/=abs(L).max(axis=0)
        err=abs(L+F[:,i:i+160].toarray()).max()
        assert err<3.e-7, err
    print('1028 matches with 10297 shared weights PASS', flush=True)


def append(s):
    solution36.append(s)
    two37.append(s)
    plane38.append(s)
    trace39.append(s)


def assemble(original, M, F):
    assert original.shape == (181650, 46052)
    E = sp.hstack([sp.csr_matrix((1028, 4735)), M, sp.csr_matrix((1028, 46052-6258))], format='csr')
    return sp.bmat([[original, None], [E, F]], format='csr')


def run(A, output, iterations=151, scale=1000.):
    print('Coupled problem', A.shape, A.nnz, flush=True)
    c = np.zeros(A.shape[1])
    c[2888] = scale
    low = np.zeros(A.shape[0])
    low[10570] = scale
    high = low.copy()
    high[10571:181650] = np.inf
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
    assert np.isfinite(x).all() and np.isfinite(r).all() and len(r)==182678
    with output.open('xb') as f:
        np.savez_compressed(f, x=x, row=r)
    print('Numerical trial score', float(t[0])+float(delta[0])*x[2888])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', nargs='?', type=Path)
    parser.add_argument('--check-map', action='store_true')
    parser.add_argument('--iterations', type=int, default=151)
    args = parser.parse_args()
    if args.check_map:
        from check_path31 import Quick
        check_map(Quick().k)
    elif not args.output or args.output.exists() or args.iterations<=0:
        parser.error('Specify a new output path and a positive iteration limit.')
    else:
        state = recover36.build()
        append(state)
        A = recover36.matrix(state)
        M, F, _ = matching(full(state.k), load())
        del state
        run(assemble(A, M, F), args.output, args.iterations)
