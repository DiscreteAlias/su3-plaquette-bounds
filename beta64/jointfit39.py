"""Numerical feasibility search with the full lattice and all complex products."""
import argparse
from pathlib import Path
import sys
from time import time as now

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.sparse.linalg import splu

sys.path.insert(0,str(Path(__file__).resolve().parent))
import recover36
import complex39 as cm
import edge39
import trace39
from price37 import CX,read


def append(s):
    cm.price39.solution36.append(s)
    cm.price39.two37.append(s)
    cm.price39.plane38.append(s)
    trace39.append(s)
    edge39.append(s)
    assert len(s.rows)==171154


def original():
    a=read('point38')
    return np.array([y/a[2889] for y in a])


def initial_graph(A, sx, cp, weights):
    # Every comparison is included. Represent the constant as an affine term.
    cs=sx.copy();cs[2889]=0.
    b=A[:,2889].toarray().ravel();b[10570]-=1.
    G=A.copy()
    G.data*=cs[G.indices]
    G.eliminate_zeros()
    n=10571
    E=G[:n]
    T=G[n:]
    del G
    # Scaled rows on the signed graph.
    norm=1/np.sqrt(np.maximum(E.power(2).sum(axis=1).A1,1.e-12))
    E=E.multiply(norm[:,None]).tocsr()
    f=-b[:n]*norm
    # The inequality metric is completed so the graph normal matrix is diagonal.
    R=abs(T)
    rs=np.maximum(R.sum(axis=1).A1,1.e-12)
    scale=weights/rs
    # Use a diagonal majorant for T.T@T, via a weighted Cauchy inequality.
    D=R.T@(scale**2*rs)
    T.data*=np.repeat(scale,np.diff(T.indptr))
    g=-b[n:]*scale
    d=1.+D
    d[CX]+=cp**2
    K=sp.bmat([[sp.diags(d),E.T],[E,-sp.eye(n)]],format='csc')
    lu=splu(K,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options={'SymmetricMode':True})
    print('graph',K.shape,lu.nnz,'ranges',np.percentile(d,[0,10,50,90,99,100]),flush=True)
    return E,T,D,f,g,lu
def initial(m,A,x0,N,cap,out,amp=3.):
    st=now()
    spm=amp/np.linalg.norm(m.M,axis=0)
    Z=np.ascontiguousarray(m.M*spm)
    R=la.cho_solve(la.cho_factor(np.eye(len(spm))+Z.T@Z),np.eye(len(spm)))
    h=R@spm; h/=spm@h
    sx=np.clip(.12+4*np.sqrt(x0),.12,4.)
    sx[CX]=np.sqrt(spm)
    sx[2889]=1.
    cp=sx[CX]/spm
    val=A[10571:]@x0
    weights=np.where(val<1.e-10,.32,np.where(val<1.e-5,.095,.025))
    weights[np.diff(A.indptr)[10571:]<4]=.48
    E,T,D,f,g,lu=initial_graph(A,sx,cp,weights)
    x=x0/sx;p=x[CX]*cp;u=m.adj(Z@p)
    w=u.copy();z=E@x;y=T@x;last=x.copy();lasty=y.copy()
    t=1.65
    for i in range(N):
        # Projection onto cones and joint matching subspace.
        X=x.clip(0.);X[2888]=min(cap/sx[2888],X[2888]);X[2889]=1.
        Y=np.maximum(y,g)
        W=cm.pos(w)
        v=m.forward(u)
        P=R@(p+Z.T@v)
        P+=h*(1.-P@spm)
        U=u+m.adj(Z@P-v)
        # Consensus and lattice graph. Last represents the implicit isotropic complement.
        rhs=(2*X-x)+T.T@(2*Y-y-lasty)+D*last
        rhs[CX]+=cp*(2*P-p)
        bq=lu.solve(np.r_[rhs,2*f-z])
        a=bq[:46052]
        e=E@a;r=T@a
        B=(2*W-w+2*U-u)*.5
        dx=a-X; dp=cp*a[CX]-P
        x+=t*dx;p+=t*dp;w+=t*(B-W);u+=t*(B-U)
        z+=t*(e-f);y+=t*(r-Y)
        last+=t*(a-last); lasty+=t*(r-lasty)
        if i%100==0 or i==N-1:
            cand=X*sx
            slack=A@cand
            mis=abs(Z@(cp*X[CX])-m.forward(W))
            err=abs(slack[:10570])
            price=slack[10571:]
            print('sync',i,round(now()-st,1),'charge',round(cand[2888],8),'eq',err.max(),'ineq',price.min(),sum(price<-1.e-7),'mom',mis.max(),'diff',np.linalg.norm(dx),np.linalg.norm(dp),flush=True)
            np.savez_compressed(out,x=cand,p=P*spm,W=W,selected=np.array([],dtype=int))


def graph(A,sx,cp,start,ids,previous):
    vals=A@start
    b=A[:,2889].toarray().ravel()
    b[10570]-=1.
    ss=sx.copy();ss[2889]=0.
    G=A.copy();G.data*=ss[G.indices]
    G.eliminate_zeros()
    n=10571
    # Include the most violated comparisons and both signs of the reinsertion rows.
    pairs=n+np.array(ids[-40:])
    norm=np.sqrt(G.power(2).sum(axis=1).A1).clip(1.e-10)
    slack=vals/norm
    special=np.union1d(pairs,n+np.argsort(slack[n:])[:380])
    special=np.union1d(special,n+np.argsort(vals[n:])[:160])
    special=np.union1d(special,previous)
    rows=np.r_[np.arange(n),special]
    remain=np.ones(len(b),bool);remain[rows]=False
    E=G[rows];T=G[remain]
    scal=1/norm[rows]
    E=E.multiply(scal[:,None]).tocsr()
    f=-b[rows]*scal
    R=abs(T)
    rs=np.maximum(R.sum(axis=1).A1,1.e-10)
    h=slack[remain]
    scale=np.select([h<0.,h<1.e-9,h<1.e-6],[.5,.14,.07],default=.017)/rs
    D=R.T@(scale**2*rs)
    T.data*=np.repeat(scale,np.diff(T.indptr))
    g=-b[remain]*scale
    d=1.+D;d[CX]+=cp**2
    # Regularize the dependent equality multipliers.
    K=sp.bmat([[sp.diags(d),E.T],[E,-sp.diags(np.r_[np.full(n,1.e-9),np.ones(len(special))])]],format='csc')
    print('factoring',K.shape,K.nnz,flush=True)
    lu=splu(K,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options={'SymmetricMode':True})
    print('graph',K.shape,lu.nnz,'ranges',np.percentile(d,[0,10,50,90,99,100]),flush=True)
    return E,T,D,f,g,lu,special
def refine(m,A,ids,N,cap,out,start,stage,amp=3.,history=7):
    st=now()
    spm=amp/np.linalg.norm(m.M,axis=0)
    Z=np.ascontiguousarray(m.M*spm)
    R=la.cho_solve(la.cho_factor(np.eye(len(spm))+Z.T@Z),np.eye(len(spm)))
    h=R@spm;h/=spm@h
    margin=2.e-7 if stage<=2 else 1.e-7
    dat=np.load(start,allow_pickle=False)
    x0=dat['x']
    sx=np.clip(.05+4*np.sqrt(x0),.05,4.)
    sx[CX]=spm**.75
    if stage>2:sx[2888]=.75
    sx[2889]=1.
    cp=sx[CX]/spm
    E,T,D,f,g,lu,special=graph(A,sx,cp,x0,ids,dat['selected'])
    x=x0/sx;p=x[CX]*cp;u=dat['W']
    w=u.copy();z=(E@x)[10571:];y=T@x;last=x.copy()
    # Last has an implicit isotropic complement. The seven diagonal margins
    # are optional interior regularization for the numerical search.
    shift=np.eye(7)[None]*margin
    cols=(x,p,u,w,z,y,last)
    sizes=np.cumsum([0]+[a.size for a in cols])
    main=np.concatenate([a.ravel()for a in cols])
    count=0
    norm=np.linalg.norm
    Y0=np.empty((history,len(main)))
    G0=np.empty_like(Y0);Gram=np.zeros((history,history))
    t=1.55
    for i in range(N):
        x,p,u,w,z,y,last=[main[a:b].reshape(q.shape)for q,a,b in zip(cols,sizes[:-1],sizes[1:])]
        X=x.clip(0.)
        if stage>=2:X[CX]=np.maximum(X[CX],2.e-11/sx[CX])
        X[2888]=min(cap/sx[2888],X[2888]);X[2889]=1.
        Y=np.maximum(y,g)
        L=np.maximum(z,f[10571:])
        W=cm.pos(w-shift)+shift
        v=m.forward(u);P=R@(p+Z.T@v);P+=h*(1.-P@spm)
        U=u+m.adj(Z@P-v)
        rhs=(2*X-x)+T.T@(2*Y-y-T@last)+D*last
        rhs[CX]+=cp*(2*P-p)
        bq=lu.solve(np.r_[rhs,f[:10571],2*L-z])
        a=bq[:46052]
        e=bq[46052+10571:]+(2*L-z)
        B=(2*W-w+2*U-u)*.5
        dx=a-X; dp=cp*a[CX]-P
        change=np.concatenate((dx,dp,(B-U).ravel(),(B-W).ravel(),e-L,T@a-Y,a-last))
        loss=norm(change)
        if not i%100 or i==N-1:
            cand=X*sx
            slack=A@cand
            mis=abs(Z@(cp*X[CX])-m.forward(W))
            err=abs(slack[:10570])
            price=slack[10571:]
            print('sync',i,round(now()-st,1),'charge',round(cand[2888],8),'eq',err.max(),'ineq',price.min(),sum(price<-1.e-7),'mom',mis.max(),'loss',loss,'step',norm(dx),norm(dp),flush=True)
            np.savez_compressed(out,x=cand,p=P*spm,W=W,selected=special)
        if i and history:
            slot=count%history
            Y0[slot]=main-prev
            G0[slot]=change-old
            count+=1
            r=min(count,history)
            Gram[:r,slot]=Gram[slot,:r]=G0[:r]@G0[slot]
            coeff=la.solve(Gram[:r,:r]+np.eye(r)*(1.e-10*loss**2+1.e-8*Gram[:r,:r].trace()/r),G0[:r]@change,assume_a='pos')
            update=coeff@Y0[:r]+t*(coeff@G0[:r])
            if norm(update)>30*loss:
                count=0
                update=0.
        else:update=0.
        prev=main;old=change
        main=main+t*change-update


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--stage',type=int,default=0)
    parser.add_argument('--start',type=Path)
    parser.add_argument('--steps',type=int)
    parser.add_argument('--cap',type=float,default=.5)
    args=parser.parse_args()
    if args.output.exists() or args.output.suffix!='.npz':
        parser.error('Specify a new .npz output file.')
    if (args.stage>0)!=(args.start is not None) or args.stage<0:
        parser.error('Supply the preceding trial for every stage after zero.')
    steps=args.steps or [2601,1801,901,2101][min(3,args.stage)]
    if steps<1 or not 0<args.cap<1:
        parser.error('Use a positive iteration count and a charge cap between zero and one.')
    s=recover36.build()
    if args.stage:
        ids=recover36.basis(s)[0]
    append(s)
    A=recover36.matrix(s)
    assert A.shape==(181725,46052)
    x=original()
    m=cm.Measure(cm.mapall(s.k),x[CX])
    del s
    if args.stage:
        refine(m,A,ids,steps,args.cap,args.output,args.start,args.stage)
    else:
        initial(m,A,x,steps,args.cap,args.output)
