"""Actual translated exchanges and common four-corner conditioning of every tensor price."""
import tensor32 as T, outer32 as O
from tensor32 import *
from itertools import product
from functools import lru_cache
from collections import Counter
from fractions import Fraction as Q
import numpy as np
C=10**7
def arm(i,u):
    h=BITS.index(i)
    return {h:u[0],(h-1)%4:u[2]}
def common(J):
    mask=15
    for i,j in J:
        mask&=sum(1<<k for k in set(arm(i,(0,)*3))|set(arm(j,(0,)*3)))
    return mask
def bins(i,j,u,v,m):
    D=arm(i,u);E=arm(j,v)
    assert all(D[k]==E[k] for k in set(D)&set(E))
    D.update(E)
    return sum(t<<k for k,t in D.items())&m
def parts(s,d,J,X):
    mask=common(J)
    rows={k:Counter()for k in range(16)if not k&~mask}
    for (i,j),x in zip(J,X):
        for u,v in live.pairs(i,j,1):
            R=rows[bins(i,j,u,v,mask)]
            for a,b in product(range(16),repeat=2):
                if not x[a]*x[b]:continue
                name=live.canon(1,d,i,j,a,b,u,v)
                c=Q(x[a]*x[b],K*K)
                R[s.k['exchange31',name,0]]+=c
                if a!=b:R[s.k['exchange31',name,1]]-=c
    return rows
def inputs(s,D,rec,check=True):
    f,d,J,X,code=rec;assert f==1
    if check:demand(f,d,J,X,code)
    z=max(abs(q)for x in X for q in x)**2
    h=FUND*Q(z,2*SCALE*K*K)
    Y=[[0]*16 for i in range(16)]
    for y,(a,b)in zip(code,P):Y[a][b]=Y[b][a]=y
    return h,[v for L in Y for v in L],parts(s,d,J,X),O.far(s,1,d),common(J)
def get(s,D,rec,input0):
    ix,lams,pr=rec
    h,Y,Z,B,mask=input0
    assert len(lams)==len(Z)and all(type(q)is int and 0<=q<=C for q in lams)
    assert len(pr)==64 and all(type(q)is int for q in pr)
    L=dict(zip(Z,lams))
    R=Counter()
    for k,M in Z.items():
        for j,v in M.items():R[j]+=v*Q(L[k],C)
    for p,M in zip(pr,B):
        for j,v in M.items():R[j]-=p*v*h/C
    tab=O.maps().tolist()
    d=read0()[ix][1]
    for r,(a,b)in enumerate(product(range(16),repeat=2)):
        # For every complete corner mask the same dual price applies to all paths.
        bound=min(L[g&mask]*Y[r]-sum(pr[k]for k in tab[r][g])for g in range(16))
        j,v=D[1,d,a,b]
        R[j]-=h*bound*v/C
    return nb.norm({i:nb.ceil(v,10**18)for i,v in R.items()if v})
@lru_cache(None)
def read0():return read('tensordirect32')
def append(s,recs):
    D=patch.positions(s);cache={}
    for rec in recs:
        ix=rec[0]
        assert type(ix)is int and 0<=ix<len(read0())
        if ix not in cache:cache[ix]=inputs(s,D,read0()[ix])
        R=get(s,D,rec,cache[ix]);assert R
        s.ge('linked32',R)
