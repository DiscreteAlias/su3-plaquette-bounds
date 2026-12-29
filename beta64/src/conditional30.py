"""Simultaneous reflection tests of conditional real trace coherences.
A plan contains only integer prices. See conditional30.md for the proof.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt
import patch28 as H
import newbase as nb
import rotate29 as rot
if not __debug__:raise SystemExit('Assertions required')
BITS=(1,2,4,8)
K=10**7
T=nb.floor(nb.t[0],10**16)
H2=18*T**6
ETA=nb.floor(nb.tp[0]/nb.t[1]**2,10**16)
def wing(i,d):
    a=BITS.index(i)
    return sum(BITS[(a+j+1)%4] for j in range(3)if d>>j&1)
def cells():
    for d,a,b in product(range(1,16),repeat=3):
        if d&a&b:yield d,a,b
def inputs():
    for d,a,b in product(range(8),repeat=3):
        yield d,a,b
def rotated(s,k):
    def col(a,b):return s.sq(0,0,a,b,k)
    return col(0,0),[col(0,j) for j in range(1,7)],[col(i,j)for i,j in product(range(1,7),repeat=2)]
def base(s,rec):
    c,codes=rec
    assert type(c)is int and 0<=c<=K
    assert len(codes)==(4 if c<K else 0)
    alpha=1-F(c,K)**2
    r=Counter()
    for k in range(4):
        r[s.sq(1,1,1,1,k)]+=8
        r[s.sq(0,0,0,0,k)]-=4*H2
        if alpha and codes[k]:
            q,u,v=rotated(s,k);A,L,B=rot.dual(codes[k],F(0))
            g=8*H2*ETA*alpha
            r[q]+=g*A
            for j in u:r[j]-=g*L
            for j in v:r[j]+=g*B
    return r
def price(s,data,rec):
    bc,extra,gram,xx=rec
    r=base(s,bc);c=F(bc[0],K)
    A={}
    for d,a,b,J,U in extra:
        assert all(type(x)is int and 1<=x<=15 for x in (d,a,b,J))
        assert d&a&b&J==J and type(U)is int and U>0
        assert (d,a,b)not in A
        A[d,a,b]=(J,F(U,K))
        j,w=data[1,d,a,b]
        r[j]+=w*F(17+J.bit_count(),18)*A[d,a,b][1]
    G={}
    for i,d,V in gram:
        assert type(i)is int and i in BITS and type(d)is int and 0<=d<8
        assert (i,d)not in G and len(V)==8
        assert all(len(z)==8 and all(type(y)is int for y in z)for z in V)
        G[i,d]=[[F(sum(u*v for u,v in zip(l,m)),K*K)for m in V]for l in V]
    X={}
    for i,d,a,b,y in xx:
        assert type(i)is int and i in BITS and all(type(u)is int and 0<=u<8 for u in (d,a,b))
        assert type(y)is int and y>=bc[0] and (i,d,a,b)not in X
        X[i,d,a,b]=F(y,K)
    for i in BITS:
        for d,a,b in inputs():
            dd,aa,bb=(wing(i,x) for x in (d,a,b))
            J,v=A.get((dd+i,aa+i,bb+i),(0,0))
            k=v if i&J else 0
            q=1+k
            f=G[i,d][a][b] if (i,d)in G else 0
            t=k-f
            x=X.get((i,d,a,b),c)
            if not (k or f or x!=c):continue
            assert x*x>=t+c*c
            loss=max((x*x-t-c*c)**2/q,max(0,t+2*c*c-2*c*x)**2/(q+1))
            j,w=data[0,dd,aa,bb]
            r[j]+=w*H2*(loss-k)
    return nb.norm({j:nb.ceil(v,10**15)for j,v in r.items()if v})
def append(s,plan):
    data=H.positions(s)
    for rec in plan:
        r=price(s,data,rec)
        assert r
        s.ge('conditional30.'+('xy' if rec[2] else 'y' if rec[0][0]==K else 'both'),r)
    return len(plan)

def loss(t,q,c):
    import numpy as np
    w=np.sqrt(q/(q+1));z=np.maximum(t,0.)
    a=np.sqrt((1+w)*(z+(1+w)*c*c))
    # (a-(1+w)*c) = z*(1+w)/(a+(1+w)*c).
    h=z-2*c*(a-(1+w)*c)
    l=h*h/(q+1)+np.minimum(t,0.)**2/q
    u=2*h*(1-c*(1+w)/np.maximum(a,1.e-40))/(q+1)+2*np.minimum(t,0.)/q
    return l,u,a-w*c
def mat(source,extra):
    import numpy as np
    kappa=np.zeros((4,8,8,8));P=np.zeros_like(kappa)
    A={(d,a,b):(J,u)for d,a,b,J,u in extra}
    for j,i in enumerate(BITS):
        for d,a,b in inputs():
            D=(wing(i,d)+i,wing(i,a)+i,wing(i,b)+i)
            P[j,d,a,b]=source[i,*D]
            J,u=A.get(D,(0,0))
            if J&i:kappa[j,d,a,b]=u/K
    return kappa,P
def refine(kappa,p,c,steps):
    import numpy as np
    q=kappa+1;F=np.zeros_like(q)
    scale=np.maximum((p/q).max(axis=(-1,-2),keepdims=True),1.e-16)
    def value(A):
        h,g,_=loss(kappa-A,q,c)
        return np.sum(p*h),p*g/scale
    b=F.copy();good,g=value(b);A=F.copy()
    for it in range(steps):
        val,g=value(A)
        U=A+.49*g
        r,V=np.linalg.eigh(.5*(U+U.swapaxes(-1,-2)))
        Z=(V*r.clip(0)[...,None,:])@V.swapaxes(-1,-2)
        val,_=value(Z)
        if val<good:b=Z.copy();good=val
        A=Z+(Z-F)*(it/(it+3));F=Z
    return b
def plan(bc,source,extra,steps):
    import numpy as np
    c=bc[0]/K
    kappa,p=mat(source,extra)
    G=[];F=np.zeros_like(kappa)
    if steps:
        r,V=np.linalg.eigh(refine(kappa,p,c,steps))
        U=np.rint(K*V*np.sqrt(r.clip(0))[...,None,:]).astype(np.int64)
        for j,i in enumerate(BITS):
            for d in range(8):
                if U[j,d].any():
                    v=U[j,d].tolist()
                    G.append([i,d,v])
                    F[j,d]=[[sum(a*b for a,b in zip(u,w))/K**2 for w in v]for u in v]
    t=kappa-F
    xx=loss(t,kappa+1,c)[2]
    X=[]
    for j,i in enumerate(BITS):
        for d,a,b in inputs():
            if t[j,d,a,b]<=0:continue
            nn=round(float(t[j,d,a,b])*K*K)+bc[0]**2
            y=max(round(K*float(xx[j,d,a,b])),isqrt(max(nn,0))+1)
            if y>bc[0]:X.append([i,d,a,b,y])
    return [bc,extra,G,X]
