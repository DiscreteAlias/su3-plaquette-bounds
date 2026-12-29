"""Joint PSD test after erasing one occupied private path in a common state."""
from live31 import *
import numpy as np
def labels(r,d):
    return [(i,u)for i in bits if not d&i for u in (pr.rr.P if r==1 else [(a,)for a in range(4)])]
def haar(s,r,d,i,u):
    name='R' if r==1 else 'seven'
    a=pr.near(i,d) if r==1 else 3-d.bit_count()
    b=u if r==1 else u[0]
    return [s.k[pr.rr.key(name,0,l,l,l,a,b)]for l in p.ad.high.SIG[r]]
def vectors(s,r,d):
    assert r in (1,3,5) and d in (0,1,3,5)
    L=labels(r,d)
    for k,(i,u)in enumerate(L):
        yield k,k,Counter(haar(s,r,d,i,u))
        for l,(j,v)in enumerate(L[:k]):
            if i==j or (u,v)not in pairs(i,j,r):continue
            R=Counter()
            for a,b in product(range(16),repeat=2):
                if (a|b)&(i|j):continue
                key=canon(r,d,i,j,a,b,u,v)
                R[s.k['exchange31',key,0]]+=1
                if a!=b:R[s.k['exchange31',key,1]]-=1
            yield k,l,R
def row(Q,x):
    R=Counter()
    for k,l,d in Q:plus(R,d,(1+(k!=l))*x[k]*x[l])
    return nb.norm(R)
def append(s,records):
    T={}
    for r,d,x in records:
        assert len(x)==len(labels(r,d)) and all(type(v)is int for v in x)
        if (r,d)not in T:T[r,d]=list(vectors(s,r,d))
        A=row(T[r,d],x);assert A
        s.ge('erase32.'+str(r),A)
