"""Numerical search for a new matrix measure along a rational lattice segment."""
from pathlib import Path
import argparse
import sys
import numpy as np
import scipy.linalg as la

sys.path.insert(0,str(Path(__file__).resolve().parent))
import recover36
import complex39 as cm
import feasible39
from price37 import read,CX


def search(m,p,W,q,start,n=450,gap=1.e-8):
    f=m.M@p
    h=m.M@(q-p)
    C=m.adj(f)
    D=m.adj(h)
    print('width',np.linalg.norm(C),np.linalg.norm(D),flush=True)
    k=8
    w=W.copy()
    eye=np.eye(7)[None]*gap
    for a in start:
        target=f+h*a
        best=np.inf
        vc=np.zeros((k,w.size));oc=vc.copy();gram=np.zeros((k,k))
        cnt=0;old=None
        for it in range(n):
            Y=cm.pos(w-eye)+eye
            G=2*Y-w
            Z=G+m.adj(target-m.forward(G))
            step=Z-Y
            loss=np.linalg.norm(step)
            if it%50==0 or it==n-1:
                cand=Y+m.adj(target-m.forward(Y))
                margin=np.linalg.eigvalsh(cand)[:,0].min()
                if loss<best:
                    best=loss;mid=Y.copy()
                print('line',a,it,loss,margin,flush=True)
                if margin>1.e-10:
                    if a==start[-1]:return cand
                    break
            if old is not None:
                j=cnt%k;cnt+=1
                vc[j]=step.ravel()-old.ravel()
                oc[j]=w.ravel()-prev.ravel()
                t=min(k,cnt)
                gram[:t,j]=gram[j,:t]=vc[:t]@vc[j]
                c=la.solve(gram[:t,:t]+np.eye(t)*(1.e-9*loss*loss+1.e-8*np.trace(gram[:t,:t])/t),vc[:t]@step.ravel(),assume_a='pos')
                update=(c@oc[:t]+1.5*(c@vc[:t])).reshape(w.shape)
                if np.linalg.norm(update)>30*loss:
                    cnt=0
                    update=0.
            else:update=0.
            prev=w;old=step
            w=w+1.5*step-update
        w=mid
    raise ArithmeticError('No strictly positive solution at the requested fraction.')

def inputs():
    a=read('point38')
    x,W=read('ceiling39')
    q=np.array([v/a[2889]for v in a[CX]])
    p=np.array([v/x[2889]for v in x[CX]])
    m=cm.Measure(cm.mapall(cm.Quick().k),q)
    inv=np.linalg.inv(m.P)
    Z=np.empty((len(W),7,7))
    Z[:,cm.ij,cm.kl]=Z[:,cm.kl,cm.ij]=np.asarray(W,float)/1.e37
    U=(inv@Z@inv.T)*m.w[:,None,None]
    return m,p,U,q


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path.')
    m,p,U,q=inputs()
    W=search(m,p,U,q,[.15,.05],n=350)
    W=search(m,p,W,q,[.1],n=1350,gap=1.e-9)
    x=feasible39.blend()
    V=cm.repair_measure(m,x[CX],W)
    recover36.write(args.output,{'blend39':V})
