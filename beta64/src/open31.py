"""Diagonal transport, higher channels and neighboring exterior tests."""
from force31 import *
import rotate29 as rot
def weights(code):
    U,B=code
    assert type(U)is type(B)is int and U>0 and B>0
    u=F(U,K);b=F(B,K)
    return tuple((F(int(q==0))-(1+b)*(1-u)**(2-q))/((1+1/b)*u*u)for q in range(3))
def cells(s,site,r):
    n,col,*_=rot.indices(s,site,0,0)
    assert r in (1,3,5) and r<n and type(r)is int
    # e has cyclic sign r, the parallel path from tail to head has
    # opposite cyclic sign. The last three links are all in that sign.
    a=nb.bar[r]
    return col(0,a,a,a),[[col(r,0,i,j)for i,j in product(range(n+1),repeat=2) if (i>0)+(j>0)==t]for t in range(3)]
def row(s,rec):
    site,r,U,B=rec
    dest,P=cells(s,site,r)
    w=weights((U,B));c=nb.floor(nb.lam(nb.L[r])[0]**4,10**20)
    R=Counter({dest:1})
    for v,J in zip(w,P):
        for k in J:R[k]-=c*v
    return nb.norm({i:nb.ceil(v,10**18)for i,v in R.items()})
def append(s,plan):
    for rec in plan:
        R=row(s,rec);assert R
        s.ge('open31.'+str(rec[1])+'.'+rot.SITES[rec[0]][0],R)
def high(s):
    D=p.patch.positions(s)
    h=nb.floor(min(nb.lam(nb.L[r])[0]**4 for r in (3,5)),10**20)
    seen=set();n0=len(s.rows)
    for i,j in ((1,2),(1,4)):
        M=[a for a in range(16)if not a&(i|j)]
        for d in M:
            X=Counter()
            for a,b,r in product(M,M,(3,5)):
                for u,v in pairs(i,j,r):
                    name=canon(r,d,i,j,a,b,u,v)
                    X[s.k['exchange31',name,0]]+=1
                    if a!=b:X[s.k['exchange31',name,1]]-=1
            for u,b in ((10,10),(10,5),(10,2),(10,1),(10,20),(10,40),(11,14),(12,4),(12,6),(12,10),(13,3)):
                u=F(u,10);b=F(b,10)
                w=weights((int(u*K),int(b*K)))
                R=X.copy()
                for a,c in product(range(16),repeat=2):
                    k,v=D[2,d,a,c];R[k]-=h*w[int(bool(a&(i|j)))+int(bool(c&(i|j)))]*v
                # The removed tail is bounded on one of the two vacant paths.
                R[s.sq(6,0,0,0,3-d.bit_count())]+=h*F(int(b*K),K+int(b*K))*F(K**2,int(u*K)**2)
                r=nb.norm({k:nb.ceil(v,10**18)for k,v in R.items()})
                sig=tuple(sorted(r.items()))
                if sig not in seen:seen.add(sig);s.ge('high31',r)
    print('higher',len(s.rows)-n0)
