"""Optional numerical six-face fit starting from common40. No proof uses convergence."""
import argparse
from pathlib import Path
import sys

import numpy as np
import scipy.linalg as la

sys.path.insert(0,str(Path(__file__).resolve().parent/'src'))
import law40
import proved
import tensor39 as t
from graph19 import read
from check_path31 import Quick


def pairs(n):
    a,b,_=law40.pairs(n)
    return a,b,np.sqrt(1.+(a!=b))


def square(U):
    """Symmetric tensor square in Frobenius coordinates."""
    a,b,w=pairs(len(U))
    i,j,h=pairs(U.shape[1])
    return .5*w[:,None]*h*(U[a,:][:,i]*U[b,:][:,j]+U[a,:][:,j]*U[b,:][:,i])


def pack(X):
    i,j,w=pairs(7)
    k=7*i+j
    return X.reshape(49,49,49)[np.ix_(k,k,k)]*w[:,None,None]*w[None,:,None]*w


def fit_data(fraction):
    x,V=read('refit39')
    y=read('point38')
    def p(x):
        return np.array([v/x[2889] for v in x[4735:6258]])
    F=np.array([t.point(i) for i in range(13)],float)/float(t.K)
    # Single-slot scale from the earlier scalar plane marginal.
    sites,jj,_,sw=t.orbit_data()
    c=((1.+(t.AX!=t.BX))*(t.BX<5))
    ell=((np.array(V,float)@c)[jj]*sw/(16*float(t.D))).reshape(169,169)
    w=F[:,3]
    d=(ell@np.outer(w,w).ravel()).reshape(13,13)@w
    U,R=la.qr(d[:,None]*F,mode='economic')
    B=la.solve(R.T,(np.array(t.characters(),float)/float(t.K))*np.array([1]*5+[-1j]*2)[:,None])
    proved.setkeys(Quick().k)
    ix,counts=proved.baseidx()
    ix=ix.reshape((7,)*6)[:,proved.bar]
    def target(B,v):
        A=np.r_[v/counts[:-1],0.][ix]
        for _ in range(6):
            A=np.tensordot(A,B,axes=([0],[1]))
        assert np.max(abs(A.imag))<1.e-8*np.max(abs(A))
        return A.real
    # Diagonalize the integrated axial block and give null modes a fixed scale.
    H=np.einsum('ijklmn,k,l,m,n->ij',target(B,p(x)),*([U.sum(0)]*4),optimize=True)
    values,O=la.eigh((H+H.T)*.5)
    L=np.hstack([U@O,la.null_space(U.T)])
    j=np.r_[np.sqrt(values[-1]/values),np.full(6,10.)]
    start=pack(target(O.T@B,p(x)))
    C=pack(target(O.T@B,(1-fraction)*p(x)+fraction*p(y)))
    return d,L,j,start,C


class Joint:
    def __init__(self,fraction,rho=3.):
        d,L,j,start,C=fit_data(fraction)
        self.rho=rho
        self.U=square(L)
        self.a,self.b,self.w=pairs(13)
        a,b=self.a,self.b
        s=j[a]*j[b]
        self.P=self.U*s
        self.den=s[:,None,None]**2+s[None,:,None]**2+s**2+3*rho**2
        k=np.flatnonzero(b<7)
        self.known=np.ix_(k,k,k)
        self.undo=(L/j)@L.T
        scale=np.linalg.norm(start*s[k,None,None])/np.sqrt(13**5)
        self.target=C/scale
        sites,jj,sign,_=t.orbit_data()
        sites=np.array(sites)
        g=law40.pairs(13)[2]
        self.r=g[sites[:,0],sites[:,1]]
        self.s=g[sites[:,2],sites[:,3]]
        idx=np.ix_(13*a+b,13*a+b)
        self.id=jj.reshape(169,169)[idx].ravel()
        self.sign=sign.reshape(169,169)[idx].ravel()
        self.zero=np.flatnonzero(self.sign[91*self.r+self.s]==0)
        self.bar=np.array(t.BAR)
        V=read('common40')[0]
        X=np.asarray(law40.slices(V),float)/float(law40.D)
        X/=d[sites].prod(axis=1)[:,None,None]*np.outer(d,d)*scale
        T=(L*j)@L.T
        self.W=T@X@T.T
        self.X=X

    def forward(self,W):
        W=W.copy()
        rows=W[self.zero]
        W[self.zero]=(rows+rows[:,self.bar][:,:,self.bar])*.5
        Y=W[:,self.a,self.b].T[:,self.id]
        neg=self.sign<0
        Y[:,neg]=W[:,self.bar[self.a],self.bar[self.b]].T[:,self.id[neg]]
        w=self.w
        Y=Y.reshape(91,91,91)*w[:,None,None]*w[None,:,None]*w
        return (self.U.T@Y@self.U).reshape(91,-1)

    def joint(self,W,X):
        """Project both copies onto the common law, matching every prescribed moment."""
        M=(self.P.T@self.forward(W)+self.rho*self.U.T@self.forward(X)).reshape(91,91,91)
        A=(M+M.transpose(1,0,2)+M.transpose(2,1,0))/self.den
        A[self.known]=self.target
        Y=self.U@A@self.U.T
        H=Y[:,self.r,self.s].T/(self.w[self.r]*self.w[self.s])[:,None]
        Z=np.empty_like(W)
        Z[:,self.a,self.b]=Z[:,self.b,self.a]=(H@self.P.T)/self.w
        return Z,self.rho*(self.undo@Z@self.undo.T)


def run(model,n):
    W=model.W
    X=model.X*model.rho
    d=np.sqrt(np.diagonal(X,axis1=1,axis2=2))
    floor=.032*d[:,:,None]*d[:,None,:]
    shift=np.eye(13)*.00006
    prev=step=None
    S,G=[],[]
    for k in range(n):
        e,U=np.linalg.eigh((W+W.transpose(0,2,1))*.5-shift)
        Y=(U*e.clip(min=0.)[:,None,:])@U.transpose(0,2,1)+shift
        T=X.clip(min=floor)
        A,B=model.joint(2*Y-W,2*T-X)
        curr=np.stack([W,X]).ravel()
        diff=np.stack([A-Y,B-T]).ravel()
        if k%50==0 or k==n-1:
            A,B=model.joint(Y,T)
            eig=np.linalg.eigvalsh(A).min()
            minimum=B.min()/model.rho
            print(k,'scaled eigenvalue',eig,'scaled mass',minimum,flush=True)
            if min(eig,minimum)>0.:
                print('Numerical candidate only. Check complete positivity and exact moments separately.')
                return
        proposal=curr+1.7*diff
        if prev is not None:
            G=(G+[diff-step])[-6:]
            S=(S+[curr-prev])[-6:]
            D=np.stack(G)
            J=D@D.T
            reg=1.e-9*(diff@diff)+1.e-7*np.trace(J)/len(G)
            coeff=la.solve(J+reg*np.eye(len(G)),D@diff,assume_a='pos')
            update=coeff@np.stack(S)+1.7*(coeff@D)
            if np.linalg.norm(update)<50*np.linalg.norm(diff):
                proposal-=update
            else:
                G,S=[],[]
        prev,step=curr,diff
        W,X=proposal.reshape(2,*W.shape)
    print('No interior candidate in this run.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fraction',type=float,default=.004)
    parser.add_argument('--steps',type=int,default=251)
    args=parser.parse_args()
    run(Joint(args.fraction),args.steps)
