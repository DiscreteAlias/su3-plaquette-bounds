"""Try to turn a simultaneous trial into a full complex four-face certificate."""
from math import gcd
from pathlib import Path
import argparse
import sys
import time
import numpy as np
import scipy.sparse as sp

sys.path.insert(0,str(Path(__file__).resolve().parent))
import recover36
import jointfit39
import complex39 as cm
from solve36 import Highs
from benchmark36 import linear,dot,COUNT
from price37 import CX


def fixed(s,x):
    # As in the real search, imposing extra equalities is a proposal heuristic.
    ids=recover36.basis(s)[0]
    deferred={j:-x[j] for j in range(4735,6258)}
    factors=recover36.eliminate(s.eq+[s.rows[i] for i in ids[:-40]+ids[-40::2]],
                                len(x),s.one,deferred=deferred)
    assert [j for j,h,r in factors if j in deferred]==[4735]
    cols,F=recover36.null_matrix(factors,len(x),s.one,fixed=deferred)
    seed=[round(max(1.e-17,float(t))*10**25) for t in x]
    seed[s.one]=10**25
    y=recover36.substitute(seed,factors)
    assert sum(y[CX])==y[s.one]
    return factors,ids,cols,F,y


def interior(s,A,x,sm=2.e-14,scale=1.e12,nit=44,pmin=2.e-11):
    st=time.time()
    x[CX]=np.maximum(pmin,x[CX])
    factors,ids,cols,F,y=fixed(s,x)
    g=np.array([v/y[s.one] for v in y])
    n=len(g)
    B=sp.vstack([sp.eye(n),A[10571:]],format='csr')
    slack=B@g
    excluded=np.zeros(len(slack),bool)
    excluded[np.array(ids)+n]=True
    excluded[4735:6258]=True
    active=np.flatnonzero((slack<sm*2.)&(~excluded))
    flo=np.full(len(slack),sm)
    h=Highs()
    for key,val in {'solver':'simplex','simplex_strategy':1,'presolve':'on','threads':1,'output_flag':False,'primal_feasibility_tolerance':5.e-8,'dual_feasibility_tolerance':1.e-7,'small_matrix_value':1.001e-11,'time_limit':480.}.items():
        h.setOptionValue(key,val)
    L=len(cols)
    cost=1.+np.random.default_rng(7).uniform(size=L)*.1
    lb=np.r_[np.maximum((sm-g[cols])*scale,0.),np.zeros(L)]
    ub=np.r_[np.full(L,np.inf),np.clip((g[cols]-sm)*scale,0.,np.inf)]
    h.addCols(2*L+1,np.r_[cost,cost,1.e8],np.r_[lb,0.],np.r_[ub,np.inf],0,[],[],[])
    excluded[cols]=True
    active=active[~excluded[active]]
    for it in range(int(nit)):
        C=(B[active]@F).tocsr()
        C.data[abs(C.data)<1.e-10]=0.; C.eliminate_zeros()
        rhs=(flo[active]-slack[active])*scale
        zero=(np.diff(C.indptr)==0)
        print('pass',it,len(active),np.count_nonzero(zero),np.max(rhs[zero],initial=0.),C.nnz,'s',round(time.time()-st),flush=True)
        rhs[zero]=0.
        M=sp.hstack([C,-C,sp.csr_matrix((~zero).astype(float).reshape(-1,1))],format='csr')
        h.addRows(M.shape[0],rhs,np.full(len(rhs),np.inf),M.nnz,M.indptr[:-1],M.indices,M.data)
        h.run()
        r=h.getInfo()
        print('status',h.getModelStatus(),r.simplex_iteration_count,r.objective_function_value,r.max_primal_infeasibility,flush=True)
        if not str(h.getModelStatus()).endswith('kOptimal'):break
        v=np.array(h.getSolution().col_value)
        u=v[:L]-v[L:-1]
        d=F@u
        z=slack+(B@d)/scale
        excluded[active]=True
        fail=np.flatnonzero((z<.1*sm)&(~excluded))
        print('errors',len(fail),z[~excluded].min(),abs(u).max()/scale,g[2888]+d[2888]/scale,flush=True)
        if not len(fail):
            return record(s,y,factors,cols,u,int(scale))
        active=fail[np.argsort(z[fail])[:1800]]
    raise ArithmeticError('No linear correction found')


def record(s,y,factors,cols,u,scale):
    ratios=[float(t).as_integer_ratio() for t in u]
    den=max(b for a,b in ratios)
    raw=[a*scale*den for a in y]
    for j,(a,b) in zip(cols,ratios,strict=True):
        raw[j]+=a*(den//b)*y[s.one]
    w=recover36.substitute(raw,factors)
    d=gcd(*w);w=[v//d for v in w]
    assert sum(w[CX])==w[s.one]
    assert all(a*y[s.one]==b*w[s.one] for a,b in zip(w[CX],y[CX],strict=True))
    tight,charge,value=linear(s,w)
    print('Linear certificate',tight,'strict upper',int(value*10**14)+1,flush=True)
    return w


def recover(s,trial,output,tag):
    from copy import copy
    base=copy(s)
    base.rows=s.rows[:COUNT]
    base.tags=s.tags[:COUNT]
    with np.load(trial,allow_pickle=False) as data:
        x=interior(base,recover36.matrix(s),data['x'])
        W=data['W']
    assert all(dot(r,x)>=0 for r in s.rows[COUNT:])
    m=cm.Measure(cm.mapall(s.k),jointfit39.original()[CX])
    p=np.array([t/x[s.one] for t in x[CX]])
    for _ in range(3):
        W+=m.adj(m.M@p-m.forward(W))
    for _ in range(501):
        if np.linalg.eigvalsh(W).min()>0:break
        C=cm.pos(W-np.eye(7)*1.e-9)+1.e-9*np.eye(7)
        W=C+m.adj(m.M@p-m.forward(C))
    R=cm.repair_measure(m,x[CX],W)
    recover36.write(output,{tag:[x,R]})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('trial',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--tag',choices=('firstcap39','ceiling39','refit39'),default='ceiling39')
    args=parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path.')
    s=recover36.build()
    jointfit39.append(s)
    recover(s,args.trial,args.output,args.tag)
