"""Joint (3) with individually chosen positive weights, including degree two.
Tags on outside links are fixed parallel projections throughout.
"""
from extend import *
from constants import dim,hi,step,T_LO
import json
@lru_cache(None)
def split(i,trunc=False):
    assert 0<=i<=5
    r=L[i]
    def upper(j):
        u=F(dim(j),3*dim(r))*hi(r,j)
        return F((10**7*u).__ceil__(),10**7)
    return [(min(L.index(j),3 if trunc else 6) if j in L else (3 if trunc else 6),upper(j)) for j in step(r,False)]
def channels(keys,split=split):
    def sq(e,c,a,b,k):return keys[(*flips(e,c,a,b),k)]
    for i,j,k in it.product(range(6),range(6),range(4)):
        yield 'jointSplit',sq(i,j,0,0,k),[(sq(a,b,1,1,k),u*v) for a,u in split(i) for b,v in split(j)]
    for i,k in it.product(range(1,6),range(4)):
        yield 'legSplit',sq(0,0,i,i,k),[(sq(1,1,a,b,k),u*v) for a,u in split(i) for b,v in split(i)]
    from rows import counts
    h=[0,2,1,3,4]
    for r,s in it.product(range(3),repeat=2):
        for g in counts(3,4):
            def n(i,j,t):
                return keys['near',min((i,j,t,g),(h[i],h[j],h[t],(g[0],g[2],g[1],g[3])))]
            yield 'histSplit',n(r,s,0),[(n(a,b,1),u*v)for a,u in split(r,True) for b,v in split(s,True)]
        for k,l in it.product(range(4),repeat=2):
            if (k,r)>(l,s):continue
            def m(i,j,t):
                return keys['bridge',min((i,j,t,k,l),(j,i,t,l,k),(h[i],h[j],h[t],k,l),(h[j],h[i],h[t],l,k))]
            yield 'pairSplit',m(r,s,0),[(m(a,b,1),u*v)for a,u in split(r,True) for b,v in split(s,True)]
def row(j,out,v):
    a=Counter()
    if len(v)!=len(out) or any(type(t)!=int or t<=0 for t in v):raise ValueError('weights')
    a[j]=-int((9*T_LO**4*10**8)//1)
    for (i,b),t in zip(out,v):
        a[i]+=(10**8*b*sum(v)/t).__ceil__()
    return a
def load(keys,forms,condition):
    table=list(channels(keys))
    for idx,v in forms:
        tag,j,out=table[idx]
        condition(row(j,out,v),tag)
def suggest(keys,x,eps=1e-10):
    import math
    cuts=[]
    for idx,(tag,j,out) in enumerate(channels(keys)):
        a=[math.sqrt(float(b)*max(0,x[i])) for i,b in out]
        h=sum(a)
        if h*h>=float(9*T_LO**4)*x[j]-eps:continue
        v=[max(1,round(20000*t/h))if h else 1 for t in a]
        r=row(j,out,v)
        if sum(x[i]*t for i,t in r.items())<-1e8*eps:cuts.append([idx,v])
    return cuts
