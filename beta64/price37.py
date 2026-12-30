"""Optional matrix-price search on two opposite faces at beta=32/5."""
import argparse
from fractions import Fraction
from pathlib import Path
import sys
import time
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recover36
import refit
import boundary35
import cone36
import proved
import two37
import verify24
import verify27
from coef19 import B, parameters
from graph19 import read
from refit import UNIT, t, delta

CC = float(parameters()[0][0])
CX = slice(4735, 6258)
IJ = np.triu_indices(4)

def project(keys):
    proved.setkeys(keys)
    ix, n = proved.baseidx()
    slot = np.arange(7**6)//49
    counts = np.bincount(slot*1524+ix, minlength=2401*1524)
    slices = counts.reshape(7, 7, 7, 7, 1524)[:, :, :, :, :-1]/n[:-1]
    co = np.array([[float(a) for a, b in row] for row in cone36.coefficients()])
    full = np.einsum('abijq, ri, sj->rsabq', slices, co, co, optimize=True)
    assert np.allclose(full, full.swapaxes(0, 1)) and np.allclose(full, full.swapaxes(2, 3))
    ans = []
    for p in boundary35.blocks():
        m = np.einsum('ai, bj, cabq->cijq', p, p, full[IJ], optimize=True)
        m[np.abs(m)<1e-16]=0
        ans.append(m)
    return ans

def fun(z):
    return np.stack([np.ones_like(z), z, z*z, np.exp(float(B)*(1+3*z)/4)/CC], axis=-1)

def values(pair):
    a, b = fun(pair.T)
    i, j = IJ
    return (a[:, i]*b[:, j]+a[:, j]*b[:, i])*.5

def flatten(m):
    i, j = np.triu_indices(m.shape[1])
    return m[:, i, j, :].reshape(-1, 1523)

def columns(loc, V):
    i, j = np.triu_indices(V.shape[1])
    return np.einsum('ia, ib->iab', values(loc), V[:, i]*V[:, j]).reshape(len(V), -1)


def grid(g):
    z = np.linspace(-1., 1., g)
    return np.array(np.triu_indices(g)).T*(2./(g-1))-1.


def local(A, p, cut):
    E = A[:, CX].tocsr()
    active = np.diff(E.indptr)>0
    pure = active&(np.diff(E.indptr)==np.diff(A.indptr))
    ids = np.flatnonzero(pure&(abs(p)>=cut))
    pp = p.copy()
    pp[ids] = 0
    return -(E.T@pp), ids, E[ids], pp


PARTS = ((0, 150, 5), (150, 180, 2))

def asmatrix(u, n):
    i, j = np.triu_indices(n)
    a = np.zeros((10, n, n))
    a[:, i, j] = u.reshape(10, -1)/(1+(i!=j))
    a[:, j, i] = a[:, i, j]
    return a

def unmatrix(Y):
    i, j = np.triu_indices(len(Y[0]))
    return (Y[:, i, j]*(1+(i!=j))).ravel()

def matrices(u):
    return [asmatrix(u[a:b], n) for a, b, n in PARTS]

def optimize(b, M, sites, x0, series, ridge=0., verbose=False):
    """Newton steps for scalar slack barriers and sampled matrix log determinants."""
    m = M.shape[1]
    W = []
    for (a, e, n), points in zip(PARTS, sites):
        i, j = np.triu_indices(n)
        F = values(points)
        FF = (F[:, :, None]*F[:, None, :]).reshape(len(F), -1)
        W.append((a, e, n, i, j, F, FF))
    # log barriers for the scalar slacks, pure prices and all sampled matrix inequalities
    def evalat(x, t, deriv=True):
        sl = b-M@x
        w = x[180:-1]
        if min(sl)<=0 or min(w)<=0:
            return np.inf
        f = -np.log(sl).sum()-np.log(w).sum()-t*x[-1]+ridge*(x[:-1]@x[:-1])/2
        if deriv:
            grad = M.T@(1./sl)
            grad[180:-1]-=1./w
            grad[-1]-=t
            grad[:-1]+=ridge*x[:-1]
            N = M/sl[:, None]
            h = N.T@N
            h[180:-1, 180:-1]+=np.diag(w**(-2))
            h[:-1, :-1]+=ridge*np.eye(m-1)
        for a, e, n, i, j, F, FF in W:
            Z = (F@asmatrix(x[a:e], n).reshape(10, -1)).reshape(-1, n, n)
            try:
                L = np.linalg.cholesky(Z)
            except np.linalg.LinAlgError:
                return np.inf
            f -= 2*np.log(L.diagonal(axis1=1, axis2=2)).sum()
            if deriv:
                R = np.linalg.inv(Z)
                R = (R+R.transpose(0, 2, 1))*.5
                grad[a:e] -= (F.T@R[:, i, j]).ravel()
                T = R[:, i[:, None], i]*R[:, j[:, None], j]+R[:, i[:, None], j]*R[:, j[:, None], i]
                d = (FF.T@T.reshape(len(F), -1)).reshape(10, 10, len(i), len(i))
                h[a:e, a:e] += d.transpose(0, 2, 1, 3).reshape(e-a, e-a)*.5
        if deriv:
            return f, grad, h
        return f
    x = x0.copy()
    for t in series:
        for it in range(55):
            f, g, h = evalat(x, t)
            scale = 1./np.sqrt(h.diagonal())
            h *= scale[None, :]*scale[:, None]
            for reg in (0, 1e-14, 1e-12, 1e-10):
                try:
                    dx = scale*cho_solve(cho_factor(h+reg*np.eye(m)), scale*g)
                    break
                except np.linalg.LinAlgError:
                    continue
            dec = g@dx
            if dec<5e-5:
                break
            alpha = 1.
            while alpha>=1.e-12 and evalat(x-alpha*dx, t, False)>f-.05*alpha*dec:
                alpha *= .5
            if alpha<1e-12:
                break
            x -= alpha*dx
        if verbose:
            print('central', t, it, x[-1], np.linalg.norm(x), dec, flush=True)
    return x

def setup(A, mm, p, cut=1.e-7):
    b, ids, W, pp = local(A, p, cut)
    assert ids.min()>10570
    M = np.vstack([*[flatten(m)for m in mm], W.toarray(), np.ones(1523)]).T.copy()
    u = np.zeros(M.shape[1])
    u[180:-1]=p[ids]
    for i, (a, e, n) in enumerate(PARTS):
        u[a:a+n*(n+1)//2]=unmatrix(np.eye(n)[None])*.001
    u[-1]=np.min(b-M@u)-.0001
    return b, M, ids, u

def test(Y, loc):
    T = values(loc)@Y.reshape(10, -1)
    return np.linalg.eigvalsh(T.reshape(-1, len(Y[0]), len(Y[0])))[:, 0]

def minimum(Y, q):
    T = np.stack([fun(q[0]), fun(q[1])])
    D = np.array([[0., 1., 2*u, 4.8*t[3]]for u, t in zip(q, T)])
    i, j = IJ
    a, b = T
    l, r = D
    H = .5*np.array([a[i]*b[j]+a[j]*b[i], l[i]*b[j]+l[j]*b[i], a[i]*r[j]+a[j]*r[i]])
    V = (H@Y.reshape(10, -1)).reshape(3, len(Y[0]), -1)
    s, U = np.linalg.eigh(V[0])
    v = U[:, 0]
    return s[0], v@V[1:]@v

def lows(Y, g=49):
    from scipy.ndimage import minimum_filter
    axis = np.linspace(-1., 1., g)
    co = np.stack([t.ravel() for t in np.meshgrid(axis, axis)], axis=1)
    eig = test(Y, co).reshape(g, g)
    ids = np.where((eig<=minimum_filter(eig, 3))&np.triu(np.ones_like(eig, dtype=bool)))
    ans = []
    for a, b in list(zip(*ids))[:28]:
        r = minimize(lambda z:minimum(Y, z), [axis[a], axis[b]], method='L-BFGS-B', jac=True, bounds=[(-1., 1.)]*2, options={'ftol':1.e-16, 'gtol':1.e-13})
        ans.append((r.fun, tuple(sorted(r.x.tolist()))))
    return sorted(ans)

def refine(A, mm, p, cut=1.e-7, steps=30):
    """Find candidate matrices by exchanging numerical contacts on the square."""
    b, M, ids, u = setup(A, mm, p, cut)
    sites = [grid(11), grid(11)]
    st = time.time()
    for iteration in range(steps):
        if not iteration:
            series = 10.**np.arange(5., 11.)
        else:
            series = 10.**np.arange(9., 12.) if iteration<12 else 10.**np.arange(10., 13.)
        u = optimize(b, M, sites, u, series, 1., verbose=(iteration==0))
        Y = matrices(u)
        viol = []
        for k, y in enumerate(Y):
            low = lows(y)
            viol.append(low[0][0])
            sites[k] = np.vstack([sites[k]]+[a for v, a in low if v<0])
        print('refit', iteration, round(time.time()-st, 1), [len(q)for q in sites], u[-1], *[float(q) for q in viol], flush=True)
        if min(viol)>-1e-12:
            break
        for (a, e, n), v in zip(PARTS, viol):
            u[a:a+n*(n+1)//2]+=unmatrix(np.eye(n)[None])*max(0., -v*1.05+1.e-13)
        u[-1]=min(u[-1], np.min(b-M[:, :-1]@u[:-1])-1e-10)
    return u, ids


K = 10**23
def proof(u, eps):
    out = []
    for y in matrices(u):
        y[0] += eps*np.eye(len(y[0]))
        out.append(np.array([round(float(v)*K)for v in y.ravel()], dtype=object).reshape(y.shape).tolist())
    return out
def norm(s):
    # The marginal sum identity is already in the signed equations.
    terms = {0:4, **{i:-2 if i<1099 or i>=1127 else -1 for i in range(1092, 1141)}}
    v = [0]*46052
    for i, val in terms.items():
        den = max(map(abs, s.eq[i].values()))
        for j, c in s.eq[i].items():
            v[j] += Fraction(c*val, den)
    assert v[s.one]==1 and all(q==-1 for q in v[4735:6258])
    assert all(q==0 for j, q in enumerate(v) if not (4735<=j<6258 or j==s.one))
    return terms
def fit(s, old_weights, ids, u, eps):
    groups = proof(u, eps)
    row, leaves = two37.projected(s.k, groups)
    assert two37.second(s.k, groups)==row
    print('projected', len(row), leaves, 'delta', u[-1])
    p = old_weights.copy()
    for i, w in zip(ids, u[180:-1], strict=True):
        p[i]=round(float(w)*UNIT)
    p.append(max(map(abs, row.values()))*(UNIT//K))
    assert UNIT%K==0
    q = refit.account(s.eq+[s.onevec]+s.rows+[row], p, 46052)
    margin = -max(q[4735:6258])-20
    print('margin', margin/UNIT, 'max other', max(x for j, x in enumerate(q)if j!=s.one and j!=s.y and not 4735<=j<6258)/UNIT)
    for k, v in norm(s).items():
        p[k]-=v*margin
    from copy import copy
    v = copy(s)
    v.rows = s.rows+[row]
    v.tags = s.tags+['joint37']
    refit.repair(v, p)
    y = verify24.pair_price(v, 'joint37', p)
    assert y==verify27.pair_weights(v, 'joint37', p)
    print('charge', y, 'strict', int((t[0]+delta[0]*y)*10**14))
    return groups, p


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise SystemExit('Choose a new output path.')
    state = recover36.build()
    A = recover36.matrix(state)
    prior = read('dualmeasure36')[:181404]
    u, ids = refine(A, project(state.k), np.asarray(prior, dtype=float)/UNIT)
    groups, p = fit(state, prior, ids, u, 1.e-11)
    recover36.write(args.output, dict(pricefirst37=groups, dualfirst37=p[:-1]+[0, 0, p[-1]]))
