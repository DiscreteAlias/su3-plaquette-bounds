"""Fit a joint price at all controls and rebuild the four-face certificate."""
import argparse
from pathlib import Path
import sys
import time
import numpy as np
from scipy.linalg import cho_factor, cho_solve

sys.path.insert(0, str(Path(__file__).resolve().parent))
import price38
import price37 as pr
import refit37 as rp
import refit
import recover36
import solve38 as plane
import hull38
import plane38
import verify24
import verify27
import two37
from refit import UNIT, t, delta

CX = pr.CX
PARTS = ((0, 825, 5), (825, 990, 2))
OLD = ['full37', 'broad37', 'wider37']


def controls(breaks):
    out=[]
    lam=4.8
    for a,b in zip(breaks,breaks[1:]):
        u,r=pr.fun(np.array([a,b]))
        # The two interior controls lie on the endpoint tangents.
        def step(h):
            k=h*lam
            return (np.expm1(k)-k-k*k/2)/(lam*(np.expm1(k)-k))
        out.extend([u,u-step(a-b)*np.array([0,1,2*a,lam*u[3]]),r-step(b-a)*np.array([0,1,2*b,lam*r[3]])])
    out.append(r)
    return np.array(out)
def table(S):
    J=plane.grid(np.arange(len(S)))
    m=plane.pair_products(S[J])
    return m
def cardinal():
    a=pr.fun(np.linspace(-1,1,8)[[0,3,5,7]])
    T=table(a/(1+plane.MU*a[:,3:]))
    return np.linalg.inv(T)
def auxrow(row):
    x=np.zeros(1523)
    for j,v in row.items():x[j-4735]=v
    return x/max(abs(x))
def setup(A,mm,U,Y,D):
    """Retain all 990 free price entries and mix the earlier linear budgets."""
    E=A[:,CX]
    pure=(np.diff(E.indptr)>0)&(np.diff(E.indptr)==np.diff(A.indptr))
    ids=np.flatnonzero(pure&(U.max(axis=0)>1.e-7))
    assert 1<=len(ids) and ids.min()>=10571
    w=U[:,ids].copy()
    U=U.copy();U[:,ids]=0.
    q=(A.T@U.T).T
    scale=q[:,2888].copy()
    assert scale.min()>0
    r=(U[:,10570]-q[:,2889])/scale
    G=r[:,None]-q[:,CX]/scale[:,None]
    b=np.r_[G[0]-.397095,1.]
    K=np.vstack([*[(Y.T@plane.flatten(m).reshape(55,-1)).reshape(-1,1523)for m in mm],
                E[ids].toarray(),D,G[0]-G[1:],np.ones(1523)]).T.copy()
    M=np.zeros((1524,K.shape[1]));M[:-1]=K
    start=990+len(ids)+len(D)
    M[-1,start:-1]=1.
    u=np.zeros(M.shape[1])
    u[start:-1]=.25/(len(U)-1)
    u[990:990+len(ids)]=np.maximum(w.mean(axis=0),1.e-9)
    u[990+len(ids):start]=1.e-7
    for a,e,n in PARTS:
        u[a:e]=np.tile(pr.unmatrix(np.eye(n)[None])*.00002,55)
    u[-1]=np.min(b-M@u)-.00015
    return b,M,ids,u,start,scale
def multimat(u,n):
    i,j=np.triu_indices(n)
    a=np.zeros((55,n,n))
    a[:,i,j]=u.reshape(55,-1)/(1+(i!=j))
    a[:,j,i]=a[:,i,j]
    return a
def level(x):
    return float(t[0])+float(delta[0])*(.397095+x)
def optimize(b,M,F,x0,series,ridge=.01,steps=55,tolerance=.005):
    """Newton steps for the scalar slacks and every control matrix together."""
    m=M.shape[1]
    FF=(F[:,:,None]*F[:,None,:]).reshape(len(F),-1)
    W=[(a,e,n,*np.triu_indices(n)) for a,e,n in PARTS]
    ts=time.time()
    def evalat(x,t,deriv=True):
        sl=b-M@x
        w=x[990:-1]
        if min(sl)<=0 or min(w)<=0:return np.inf
        f=-np.log(sl).sum()-np.log(w).sum()-t*x[-1]+ridge*(x[:-1]@x[:-1])/2
        if deriv:
            grad=M.T@(1./sl)
            grad[990:-1]-=1./w
            grad[-1]-=t
            grad[:-1]+=ridge*x[:-1]
            N=M/sl[:,None]
            h=N.T@N
            h[990:-1,990:-1]+=np.diag(w**(-2))
            h[:-1,:-1]+=ridge*np.eye(m-1)
        for a,e,n,i,j in W:
            Z=(F@multimat(x[a:e],n).reshape(55,-1)).reshape(-1,n,n)
            try:L=np.linalg.cholesky(Z)
            except np.linalg.LinAlgError:
                if deriv:raise
                return np.inf
            f-=2*np.log(L.diagonal(axis1=1,axis2=2)).sum()
            if deriv:
                R=np.linalg.inv(Z)
                R=(R+R.transpose(0,2,1))*.5
                grad[a:e]-=(F.T@R[:,i,j]).ravel()
                T=R[:,i[:,None],i]*R[:,j[:,None],j]+R[:,i[:,None],j]*R[:,j[:,None],i]
                d=(FF.T@T.reshape(len(F),-1)).reshape(55,55,len(i),len(i))
                h[a:e,a:e]+=d.transpose(0,2,1,3).reshape(e-a,e-a)*.5
        if deriv:return f,grad,h
        return f
    x=x0.copy()
    for t in series:
        for it in range(steps):
            f,g,h=evalat(x,t)
            scale=1./np.sqrt(h.diagonal())
            h*=scale[None,:]*scale[:,None]
            for reg in (0.,1e-14,1e-12,1e-10,1e-8):
                try:
                    dx=scale*cho_solve(cho_factor(h+reg*np.eye(m)),scale*g)
                    break
                except np.linalg.LinAlgError:continue
            else:raise ValueError('Hessian')
            dec=g@dx
            if dec<tolerance:break
            alpha=1.
            while alpha>=1.e-12 and evalat(x-alpha*dx,t,False)>f-.05*alpha*dec:alpha*=.5
            if alpha<1e-12:break
            x-=alpha*dx
        print('step',round(time.time()-ts,2),t,it,level(x[-1]),np.linalg.norm(x),dec,flush=True)
        yield x


def search(s, options, rows, oldrows, g):
    D = np.stack([auxrow(r) for r in rows+oldrows])
    Y = cardinal()
    b, M, ids, x, start, scale = setup(recover36.matrix(s), plane.project(s.k), options, Y, D)
    knots = np.linspace(-1., 1., g+1)
    W = controls(knots)
    T = table(W/(1+plane.MU*W[:, 3:]))
    F = T@Y
    for u in optimize(b, M, F, x, 10.**np.arange(5, 14.5)):
        coef = np.r_[1.-u[start:-1].sum(), u[start:-1]]/scale
        prices = [(Y@u[a:e].reshape(55, -1)).reshape(-1) for a, e, n in PARTS]
    return ids, coef, np.r_[*prices, u[990:start], u[-1]]


def refine(s, options, rows, oldrows, full=False):
    """Warm-start both price blocks on six equal intervals."""
    D = np.stack([auxrow(r) for r in rows+oldrows])
    Y = cardinal()
    b, M, ids, _, start, scale = setup(recover36.matrix(s), plane.project(s.k), options, Y, D)
    W = controls(np.linspace(-1., 1., 7))
    F = table(W/(1+plane.MU*W[:, 3:]))@Y
    seed = 'start38.npz' if full else 'net38.npz'
    with np.load(price38.SEARCH/seed, allow_pickle=False) as prev:
        assert np.array_equal(ids, prev['ids'])
        u = prev['basis'].copy()
    stages = [(11, 46)] if full else [(11, 18), (12, 46)]
    for first, steps in stages:
        for a, e, n in PARTS:
            mat = (F@multimat(u[a:e], n).reshape(55, -1)).reshape(-1, n, n)
            bump = max(2.e-12, -np.linalg.eigvalsh(mat).min()+2.e-12)
            u[a:e] += np.tile(pr.unmatrix(np.eye(n)[None])*bump, 55)
        u[-1] = np.min(b[:-1]-M[:-1, :-1]@u[:-1])-1.e-10
        for v in optimize(b, M, F, u, 10.**np.arange(first, 15.), steps=steps, tolerance=.025):
            u = v
    coef = np.r_[1.-u[start:-1].sum(), u[start:-1]]/scale
    prices = [(Y@u[a:e].reshape(55, -1)).reshape(-1) for a, e, n in PARTS]
    return ids, coef, np.r_[*prices, u[990:start], u[-1]]


def trial_prices():
    # Discard all 990 prices from the finite trial. The linear part is a
    # proposal for the free mixture, subject to the final integer repair.
    with np.load(price38.SEARCH/'trial38.npz', allow_pickle=False) as d:
        source = d['row']
        assert source.shape == (182394,) and np.isfinite(source).all()
        price = source[:price38.BASE].copy()
    price[10571:] = np.maximum(0., price[10571:])
    return price


def restore(s, fresh=False, fine=False, full=False):
    rows = plane38.checks(s.k)
    oldrows = [two37.supporting(s.k, k)[0] for k in OLD]
    options = rp.proposals(rp.TRIAL)
    if full:
        options = np.vstack([options, trial_prices()])
        fine = True
    g = 6 if fine else 3
    tag = 'full38' if full else 'fine38' if fine else 'net38'
    if fresh and fine:
        ids, coef, u = refine(s, options, rows, oldrows, full)
    elif fresh:
        ids, coef, u = search(s, options, rows, oldrows, g)
    else:
        with np.load(price38.SEARCH/(tag+'.npz'), allow_pickle=False) as d:
            ids, coef, u = d['ids'], d['coef'], d['u']
            assert d['old'].tolist()==OLD and len(d['knots'])==g+1
    assert len(u)==990+len(ids)+len(rows)+len(OLD)+1
    groups = []
    for a, b, n in PARTS:
        mat = multimat(u[a:b], n)
        mat[0] += np.eye(n)*(2.e-12 if fine and not full else 3.e-12)
        groups.append(np.array([round(float(t)*UNIT) for t in mat.ravel()],
                               dtype=object).reshape(mat.shape).tolist())
    row, count = hull38.projected(s.k, groups, g)
    assert row == hull38.second(s.k, groups)
    print('Certified', count, 'control tuples and', len(row), 'vertex entries')
    s.rows += oldrows[::-1]+rows+[row]
    s.tags += OLD[::-1]+['square38']*len(rows)+[tag]
    p = price38.mix(options, coef)
    for i, w in zip(ids, u[990:990+len(ids)], strict=True):
        p[i] = round(float(w)*UNIT)
    vec = np.r_[u[-4:-1][::-1], u[990+len(ids):-4]]
    p += [round(float(y)*UNIT) for y in vec]+[max(map(abs, row.values()))]
    q = refit.account(s.eq+[s.onevec]+s.rows, p, 46052)
    margin = -max(q[CX])-20
    for k, v in pr.norm(s).items():
        p[k] -= v*margin
    refit.repair(s, p)
    y = verify24.pair_price(s, tag, p)
    assert y == verify27.pair_weights(s, tag, p)
    # Retain the earlier rows with zero prices where appropriate.
    padded = p[:price38.BASE]+[0]*3+p[price38.BASE:-1]+[0]*(1+int(fine)+int(full))+[p[-1]]
    return {'price'+tag:[g, groups], 'dual'+tag:padded}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--search', action='store_true')
    parser.add_argument('--fine', action='store_true', help='Use six intervals and 18,145 control tuples')
    parser.add_argument('--full', action='store_true', help='Include the simultaneous four-face trial')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path.')
    recover36.write(args.output, restore(recover36.build(), args.search, args.fine, args.full))
