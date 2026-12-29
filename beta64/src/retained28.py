"""Project the shared edge onto each central representation before summing.
The integer test set includes both one subset and all subsets of a given size.
"""
from patch28 import *
from newbase import dim, step, lam, floor
from functools import cache
from math import comb
@cache
def charges(k):
    assert 2<=k<=4
    A=[0,0,0]
    for signs in product((False,True),repeat=k):
        D=Counter({(0,0):1})
        for dual in signs:
            E=Counter()
            for j,n in D.items():
                for u in step(j,dual):E[u]+=n
            D=E
        assert sum(dim(*j)*n for j,n in D.items())==3**k
        for j,n in D.items():
            A[min(2,sum(j))]+=3**k*dim(*j)*n*lam(j)[0]*t[0]**(5*k)
    return tuple(floor(v,10**22) for v in A)
def pools(data,k,f,d,m):
    assert m==0 or (m.bit_count()==k and m&d==m)
    V={}
    for a,b in combinations_with_replacement(range(16),2):
        w=a&b&d;n=w.bit_count()
        if n<k or w&m!=m:continue
        masks=[m] if m else [v for v in range(1,16)if v&w==v and v.bit_count()==k]
        if m:cost=1
        elif k==2 and f==0:cost=cap(n)
        else:cost=Q(8+comb(n,k),9)
        R=Counter()
        j,r=data[f,d,a,b]
        R[j]+=r*cost
        for v in masks:
            j,r=data[0,d^v,a^v,b^v]
            R[j]-=r*charges(k)[f]
        V[a,b]=R
    return V
def types():
    for k in (2,3,4):
        for d in ZSET[1:]:
            if d.bit_count()<k:continue
            for m in range(16):
                if m and (m==d or m.bit_count()!=k or m&d!=m):continue
                for f in range(3):
                    if f==0 and k==2 and not m:continue
                    yield k,f,d,m
def append(s,plan=()):
    data=positions(s);ini=len(s.rows);seen=set()
    def emit(r,kind):
        rr=norm(r)
        key=tuple(sorted(rr.items()))
        if rr and key not in seen:
            seen.add(key);s.ge('retain28.'+kind,rr)
    tables={g:pools(data,*g) for g in types()}
    for (k,f,d,m),V in tables.items():
        for x in elementary():
            emit(proposal(V,x),str(k)+'.'+str(f))
    for u,x in plan:emit(proposal(tables[tuple(u)],x),'mix')
    print('Projected',ini,len(s.rows),Counter(s.tags[ini:]),flush=True)
