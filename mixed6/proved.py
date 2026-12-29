"""Directed integer evaluation of site-reflection matrices with plane factors."""
from itertools import product
from collections import Counter
from math import factorial,prod
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
N=60
P=10**24
bar=(0,2,1,4,3,5,6)
def ceil(a,b):return -(-a//b)
@lru_cache(None)
def alphas():
    a=Counter({(0,0):1})
    total=Counter()
    for j in range(N+1):
        assert sum(v*(x+1)*(y+1)*(x+y+2)//2 for (x,y),v in a.items())==6**j
        c=Counter()
        for (x,y),val in a.items():
            total[x,y]+=val*(factorial(N)//factorial(j))
            for p,q in ((x+1,y),(x-1,y+1),(x,y-1),(x,y+1),(x+1,y-1),(x-1,y)):
                if min(p,q)>=0:c[p,q]+=val
        a=c
    tail=F(6**(N+1)*(N+2),(N+1)*(N-4))
    z=total[0,0]
    return [(F(1),F(1))]+[(t/(z+tail),(t+tail)/z) for t in (total[1,0],total[0,1],total[2,0],total[0,2],total[1,1])]
def layout(t):
    m,z,h=t
    assert (1<=m<=4 and 0<=z<=4-m and h in (0,1))
    A=['T']*m+['I']*z+['V']*(4-m-z)
    if h:
        assert m==2 or m+z==2 or (m,z)==(1,2)
        j=3 if (m,z)==(1,2) else 2
        A[1],A[j]=A[j],A[1]
    return A
def tensor(c):
    if c=='I':return np.ones((7,1,1),dtype=np.int64)
    if c=='V':return np.arange(7).reshape(7,1,1).__eq__(0).astype(np.int64)
    # product of traces (one conjugated), on basis 1, chi3, chibar
    M=np.zeros((7,3,3),dtype=np.int64)
    for i,p in enumerate([[0],[2],[1],[1],[0,5],[2,3],[2],[1,4],[0,5]]):
        for j in p:M[j,i//3,i%3]=1
    return M
@lru_cache(None)
def orbitlists():
    # Use the orbit representatives from the reconstructed system.
    return keys0
def setkeys(keys):
    global keys0
    keys0={v:i-4735 for (t,*args),i in keys.items() if t=='vertex' for v in args}
    assert len(keys0)==1523 and set(keys0.values())==set(range(1523))
    orbitlists.cache_clear()
    baseidx.cache_clear()
    group.cache_clear()
@lru_cache(None)
def baseidx():
    key=orbitlists()
    a=[]
    for x,y,*s in product(range(7),repeat=6):
        t=[x,bar[y]]+s
        orb=min(tuple(sorted(tuple(sorted((g[p],g[q])))for p,q in zip(t[::2],t[1::2])))for g in (bar,range(7)))
        a.append(key.get(orb,1523))
    ix=np.array(a)
    n=np.bincount(ix)
    assert len(n)==1524 and all(96%j==0 for j in n[:-1])
    return ix,n
@lru_cache(None)
def group(t):
    A=layout(t)
    alpha=alphas()
    tri=[0,1,1,3,3,5,6]
    ix,n=baseidx()
    groups={}
    ll=[];hh=[];ids=[]
    for s in product(range(7),repeat=4):
        lab=tuple(sorted(tri[j]for j,b in zip(s,A)if b=='T'))
        if lab not in groups:
            groups[lab]=len(groups)
            if 6 in lab:lo=hi=0
            else:
                lo=P//prod(alpha[j][1]for j in lab)
                v=F(P)/prod(alpha[j][0]for j in lab)
                hi=ceil(v.numerator,v.denominator)
                assert 0<lo<=hi<=lo+2
            ll.append(int(lo));hh.append(int(hi))
        ids.append(groups[lab])
    label=ix*len(groups)+np.tile(ids,49)
    code,sub=np.unique(label,return_inverse=True)
    return sub,[(int(i//len(groups)),ll[i%len(groups)],hh[i%len(groups)])for i in code]
def exactrow(t,g,scale=10**11):
    t=tuple(t)
    A=list(map(tensor,layout(t)))
    assert len(g)==7*3**t[0] and all(type(v)==int and abs(v)<=10000 for v in g)
    mag=max(map(abs,g))**2
    assert mag
    x=np.array(g,dtype=np.int64).reshape([7]+[a.shape[1]for a in A])
    y=np.multiply.outer(x,x).transpose(0,5,1,6,2,7,3,8,4,9)
    for U in A:y=np.tensordot(y,U,axes=([2,3],[1,2]))
    # Products have at most 3^4 summands bounded by 10^8.
    # Even the entire 7^6-entry sum is within the int64 range.
    assert 7**6*3**4*mag<2**63
    sub,codes=group(t)
    packed=np.zeros(len(codes),dtype=np.int64)
    np.add.at(packed,sub,y.ravel())
    out=[0]*1523
    for j in np.flatnonzero(packed):
        i,lo,hi=codes[j]
        if i==1523:continue
        h=int(packed[j])
        out[i]+=h*(hi if h>0 else lo)
    n=baseidx()[1]
    return {4735+i:r for i,h in enumerate(out) if h and (r:=ceil(h*scale,int(n[i])*P*mag))}
def exact_rows(rows):
    return [exactrow(t,g)for t,g in rows]
