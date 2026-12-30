"""Full complex moment map and a positive-matrix search on the projected vertex system."""
import argparse
from itertools import product
from pathlib import Path
import sys
import time
import numpy as np
import scipy.linalg as la
from scipy.linalg import solve_triangular, cho_solve, cho_factor

sys.path.insert(0,str(Path(__file__).resolve().parent))
import recover36
import solve38 as plane
import boundary35
import phase38
import cone36
import proved
import price37
import price39
import refit37
import net38
import tensor39
import trace39
from price37 import CX, fun, read
from check_path31 import Quick


ij,kl=np.triu_indices(7)
even=(ij<5)==(kl<5)
a,b=ij[even],kl[even]
c,d=ij[~even],kl[~even]
def extra(keys):
    proved.setkeys(keys)
    ix, sizes=proved.baseidx()
    j=np.arange(7**6)//343
    table=np.bincount(j*1524+ix,minlength=343*1524).reshape(7,7,7,1524)[:,:,:,:-1]/sizes[:-1]
    u=np.column_stack(boundary35.blocks())
    inv=np.array([1/float(x)for x,y in proved.alphas()]+[0.])
    yy=np.array([2,-1,-1,-1,-1,2,0])*.25
    y=np.array([0,1,-1,0,0,0,0])*.5
    xy=np.array([0,-1,1,1,-1,0,0])*.5
    v=np.stack([yy,y,(2./9)*xy-(1./3)*y])*inv[None,:]
    m=np.einsum('ai,bj,abkv,tk->tijv',u,u,table,v,optimize=True)
    assert np.max(abs(m[0]-m[0].swapaxes(0,1)))<1e-13
    assert np.max(abs(m[1:]+m[1:].swapaxes(1,2)))<1e-13
    m[1:,5:,:]*=-1
    return m
def full(keys):
    m=np.zeros((58,7,7,1523))
    m[:55,:5,:5],m[:55,5:,5:]=plane.project(keys)
    m[55:]=extra(keys)
    return m
def take(m):
    return np.vstack([m[:56,a,b,:].reshape(56*18,-1),m[56:,c,d,:].reshape(20,-1)])
def feature(z,v):
    F=fun(z)[:,:,3]
    scale=F.prod(axis=1)[:,None,None]/(4*F[:,:,None])
    return np.hstack([plane.values(z),np.sum(scale*np.stack([v*v,v,z*v],axis=2),axis=1)])
def limit(z):
    r=np.sqrt(np.maximum(0,4.5*(1.+z)))
    def value(r):return .5*np.sqrt(np.maximum(0.,(3.-r)**3*(1.+r)))
    return value(-r),value(r)

def diagnose(k,p,m):
    rr=np.array([phase38.P[1],phase38.P[3]],float)
    ss=np.array(phase38.S)[[0,1,3,5,6]]
    ii=np.array([phase38.R[1],phase38.R[3]],float)
    # X=(9 z+3)/2
    cross=m[-2:]@p
    A=np.sum((m[-3]@p)[:5,:5]*np.outer(ss,ss))*4/2500
    B=4*ss@(cross[0,:5,5:]@(rr+1.5*ii)+cross[1,:5,5:]@(4.5*ii))/2500
    print('diag',A,B,flush=True)
    return A,B

def table(samples):
    i,j=np.triu_indices(7)
    s,u,v,w=samples.transpose(1,0,2)
    f=.5*(s[:,i]*u[:,j]+s[:,j]*u[:,i])
    g=.5*(v[:,i]*w[:,j]+v[:,j]*w[:,i])
    h,k=np.triu_indices(28)
    return .5*(f[:,h]*g[:,k]+f[:,k]*g[:,h])
def rows():
    ids=plane.grid(np.arange(7))
    parity=(ids>=5).sum(axis=1)
    return ids,np.where(parity%2==0)[0],np.where(parity%2==1)[0],(-1.)**(parity//2)
def coefs():
    ev=np.array([[float(t)for t,u in row]for row in cone36.coefficients()])
    inv=np.r_[[1/float(t)for t,u in proved.alphas()],0.]
    yy=np.array([2,-1,-1,-1,-1,2,0])*.25
    y=np.array([0,1,-1,0,0,0,0])*.5
    xy=np.array([0,-1,1,1,-1,0,0])*.5
    return np.vstack([ev,np.stack([yy,y,(2./9)*xy-y/3])*inv])
def mapall(keys):
    proved.setkeys(keys)
    ix,sizes=proved.baseidx()
    ids,even,odd,sign=rows()
    U=np.column_stack(boundary35.blocks()).astype(float)
    co=coefs()
    w=table(co.T[np.array(list(product(range(7),repeat=4)))])*sign
    t=np.zeros((49,1524,406))
    for j,x in enumerate(ix.reshape(49,2401)):np.add.at(t[j],x,w)
    T=t[:,:1523,:].reshape(7,7,1523,406).transpose(3,0,1,2)/sizes[:-1]
    m=np.einsum('ai,bj,cabq->cijq',U,U,T,optimize=True)
    m[odd,5:]*=-1.
    print('sym',np.max(abs(m-m.transpose(0,2,1,3))),abs(m[even][:,c,d]).max(),abs(m[odd][:,a,b]).max(),flush=True)
    assert np.max(abs(m-m.transpose(0,2,1,3)))<1e-13
    assert abs(m[even][:,c,d]).max()<1.e-13 and abs(m[odd][:,a,b]).max()<1.e-13
    m[abs(m)<1.e-15]=0
    orig=full(keys)
    real=np.where((ids<4).all(axis=1))[0]
    single=[]
    for k in (4,5,6):
        single.append(np.where((np.sort(ids,axis=1)==[3,3,3,k]).all(axis=1))[0][0])
    print('projection',real.shape, np.max(abs(m[np.r_[real,single]]-orig)),flush=True)
    assert np.max(abs(m[np.r_[real,single]]-orig))<1.e-13
    return m
def gridsets(mode=0):
    if mode==0:
        s=[-1.,-.20,.82,1.95,3.]
        t=[-1.5,-.94,-.13,1.30]
    else:raise ValueError('Unknown grid')
    s=np.asarray(s);t=np.asarray(t)
    im=limit((4*t-3)/9)[1]
    z=(4*np.r_[s,t,t]-3)/9
    v=np.r_[np.zeros(len(s)),im,-im]
    bar=np.r_[np.arange(len(s)),np.arange(len(t))+len(s)+len(t),np.arange(len(t))+len(s)]
    return z,v,bar
def orbits(mode):
    z,t,bar=gridsets(mode)
    J=plane.grid(np.arange(len(z)))
    def canon(row):
        p,q=sorted((tuple(sorted(row[:2])),tuple(sorted(row[2:]))))
        return (*p,*q)
    keep=np.array([tuple(r)<=canon(bar[r]) for r in J])
    return z[J[keep]],t[J[keep]]
def base(m,p):
    v=m[0]@p
    return la.cholesky(v+np.eye(7)*1e-14,lower=True)
class Measure:
    def __init__(self,allm,p,mode=0):
        ids,e,o,sign=rows()
        z,t=orbits(mode)
        f=fun(z)
        v=np.concatenate([f,np.stack([t*t,t,z*t],axis=-1)],axis=2)
        wt=(1+.12*f[:,:,3]).prod(axis=1)
        H=table(v)/wt[:,None]
        self.P=base(allm,p)
        inv=np.linalg.inv(self.P)
        self.sc=np.sqrt(1.+(a!=b))
        self.z=z;self.t=t;self.w=wt
        print('sites',len(z),flush=True)
        Ms=[];Fs=[];Qs=[]
        for k,r,u,v,scale in [(0,e,a,b,self.sc),(1,o,c,d,np.sqrt(2.))]:
            B=H[:,r].copy()
            R=la.cholesky(B.T@B,lower=True)
            Q=solve_triangular(R,np.eye(len(R)),lower=True)
            F=B@Q.T
            T=np.einsum('ia,jb,cabq->cijq',inv,inv,allm[r],optimize=True)
            M=(Q@T[:,u,v].reshape(len(r),-1)).reshape(len(r),len(u),-1)
            M=(M*np.asarray(scale).reshape(1,-1,1)).reshape(-1,1523)
            print('sector',len(r),M.shape,'condition',np.linalg.cond(R),'max',abs(M).max(),'error',abs(F.T@F-np.eye(len(r))).max(),flush=True)
            Ms.append(M);Fs.append(F);Qs.append(Q)
        self.M=np.ascontiguousarray(np.vstack(Ms))
        self.E,self.O=Fs
        self.Q=Qs
        self.cut=len(Ms[0])
        self.L=len(z)
    def adj(self,v):
        X=np.empty((self.L,7,7))
        X[:,a,b]=X[:,b,a]=(self.E@v[:self.cut].reshape(226,18))/self.sc
        X[:,c,d]=X[:,d,c]=(self.O@v[self.cut:].reshape(180,10))/np.sqrt(2.)
        return X
    def forward(self,Y):
        return np.r_[((self.E.T@Y[:,a,b])*self.sc).ravel(),((self.O.T@Y[:,c,d])*np.sqrt(2.)).ravel()]
    def test(self):
        u=np.random.default_rng(7).normal(size=5868)
        assert abs(self.forward(self.adj(u))-u).max()<2e-6


def check_map():
    keys=Quick().k
    m=mapall(keys)
    x=read('point38')
    p=np.asarray(x[CX],float)/x[2889]
    A,B=diagnose(keys,p,full(keys))
    assert abs(A-.00088291284612386)<1e-12 and abs(B+.0022340514671148)<1e-12
    meas=Measure(m,p)
    meas.test()
    print('All 5868 entries, real projection and phase comparison PASS',flush=True)
    return meas,p


def constraints(s):
    options=np.vstack([refit37.proposals(refit37.TRIAL),net38.trial_prices()])
    G,_,_,E=price39.budgets(recover36.matrix(s),options)
    price39.solution36.append(s)
    price39.two37.append(s)
    price39.plane38.append(s)
    T=np.vstack([net38.auxrow(r) for r in s.rows[170833:]])
    J=np.vstack([net38.auxrow(r) for r in trace39.checks(s.k,'joint39')])
    return np.vstack([E,T,J,.3973-G])


def pos(w):
    e,v=np.linalg.eigh((w+w.transpose(0,2,1))*.5)
    return (v*np.maximum(0,e[:,None,:]))@v.transpose(0,2,1)
def iteration(m,B,n,amplitude,seed,ridge=2.e-8,history=12):
    M=m.M; S=amplitude/np.linalg.norm(M,axis=0)
    Z=np.ascontiguousarray(M*S)
    H=B*S
    H/=np.linalg.norm(H,axis=1)[:,None]
    H[-4:]*=4.
    mat=np.eye(len(S))+Z.T@Z+H.T@H
    R=cho_solve(cho_factor(mat),np.eye(len(S)))
    h=R@S
    st=time.time()
    assert len(B)==235
    p0,w=seed
    x=p0/S;z=H@x
    if w is None:w=m.adj(Z@x)
    l=len(x)+len(z)+w.size
    print('setup',l,flush=True)
    z0=len(x)+len(z)
    V=np.zeros((history,l));D=np.zeros_like(V)
    main=np.concatenate([x,z,w.ravel()])
    best=1.e10
    eye=np.eye(7)[None]*ridge
    gram=np.zeros((history,history))
    cnt=0
    for it in range(n):
        x,z,w=main[:1523],main[1523:z0],main[z0:].reshape(-1,7,7)
        P,Q,W=np.maximum(x,ridge),np.maximum(z,ridge),pos(w-eye)+eye
        u=2*P-x; r=2*Q-z; v=2*W-w
        f=m.forward(v)
        a=R@(u+Z.T@f+H.T@r)
        a+=h*((1.-S@a)/(S@h))
        b=H@a
        v+=m.adj(Z@a-f)
        step=np.concatenate([a-P,b-Q,(v-W).ravel()])
        loss=np.linalg.norm(step)
        if not it%100 or it==n-1:
            err=Z@P-m.forward(W)
            print('dr',it,round(time.time()-st,1),loss,np.linalg.norm(err),abs(err).max(),P@S,np.min(B@(P*S)),flush=True)
            if loss<best:
                result=P*S,W
                best=loss
            if loss<ridge/50:break
        if it and history:
            slot=(cnt%history)
            D[slot]=step-old;V[slot]=main-prev
            cnt+=1
            k=min(cnt,history)
            gram[:k,slot]=gram[slot,:k]=D[:k]@D[slot]
            a=la.solve(gram[:k,:k]+np.eye(k)*(1.e-10*loss**2+1e-9*gram[:k,:k].trace()/k),D[:k]@step,assume_a='pos')
            update=a@(V[:k]+1.5*D[:k])
            if np.linalg.norm(update)>30*loss:
                cnt=0
                update=0.
        else:update=0.
        prev=main;old=step
        main=main+(1.5 if history else 1.7)*step-update
    return result


def repair_measure(meas,p,W):
    keys=Quick().k
    A,e=tensor39.target(keys,p)
    N=96*sum(p)
    inv=la.inv(meas.P)
    wt=meas.w[:,None,None]
    def orig(W):
        g=(meas.P@W@meas.P.T)/wt
        return np.array([[round(float(v)*tensor39.D) for v in w] for w in g[:,tensor39.AX,tensor39.BX]],dtype=object)
    R=orig(W)
    ids,ev,od,signs=rows()
    mask=np.ravel_multi_index(ids.T,(7,)*4)
    def flat(r,idx,a,b,sc,Q):
        u=inv@r[idx]@inv.T
        return ((Q@u[:,a,b])*sc).ravel()
    for it in range(4):
        T,h=tensor39.achieved(R)
        f=A*(16*tensor39.D)-T*N
        target=16*N*tensor39.D*tensor39.K**4
        error=np.array(f[:,mask]/target,float)
        B=np.empty((406,7,7))
        B[:,tensor39.AX,tensor39.BX]=B[:,tensor39.BX,tensor39.AX]=error.T
        y=np.r_[flat(B,ev,a,b,meas.sc,meas.Q[0]),flat(B,od,c,d,np.sqrt(2.),meas.Q[1])]
        Delta=meas.adj(y)
        print('correction',it,abs(f).max()/target,np.linalg.norm(y),abs(Delta).max(),np.linalg.eigvalsh(W).min(),flush=True)
        if abs(f).max()/target<1.e-29:break
        W=W+Delta
        R+=orig(Delta)
    guard=tensor39.verify(keys,p,R.tolist())
    print('passed',guard,flush=True)
    return R.tolist()


def rebalance(meas,pp,W,file):
    p=[round(float(x)*10**31)for x in pp]
    R=repair_measure(meas,p,W)
    recover36.write(file,{'projection39':[p,R]})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',nargs='?',type=Path)
    args=parser.parse_args()
    if args.output and args.output.exists():
        parser.error('Use a new output path.')
    meas,x=check_map()
    if args.output:
        B=constraints(recover36.build())
        seed=iteration(meas,B,1801,4.,(x,None),ridge=0.,history=0)
        p,W=iteration(meas,B,2601,3.,seed)
        rebalance(meas,p,W,args.output)
