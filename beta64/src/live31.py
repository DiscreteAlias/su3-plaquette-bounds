"""Explicit real path exchanges. One column pair per orbit of a refined cell."""
from collections import Counter,defaultdict
from itertools import product,combinations
from functools import lru_cache
from fractions import Fraction as F
import pathrp31 as pr, path31 as p, newbase as nb, check_path31 as chk
from graph19 import read
if not __debug__:raise SystemExit('assertions required')
bits=p.BITS
D4=[(a,e)for a in range(4)for e in (1,-1)]
@lru_cache(None)
def turn(h,a,e):return sum(1<<((a+e*k)%4) for k in range(4)if h>>k&1)
@lru_cache(None)
def canon(r,d,i,j,b,c,u,v):
 seq=[]
 for a,e in D4:
    f=lambda x: turn(x,a,e)
    l,m=sorted((f(b),f(c)))
    g,h=sorted(((f(i),u[::e]),(f(j),v[::e])))
    seq.append((r,f(d),l,m,g,h))
 return min(seq)
def pairs(i,j,r):
 if r!=1:return list(product([(k,) for k in range(4)],repeat=2))
 A,B=bits.index(i),bits.index(j)
 if (A-B)%4==2:return list(product(pr.rr.P,repeat=2))
 return [(u,v)for u,v in product(pr.rr.P,repeat=2)if u[(B-A)%4-1]==v[(A-B)%4-1]]
def plus(R,A,g=1):
 for j,c in A.items():R[j]+=g*c
def append(s,plan):
 data=p.patch.positions(s)
 col={};start=len(s.k);n0=len(s.rows);seen=set()
 def emit(k,R):
    row=nb.norm({j:nb.ceil(c,10**17)for j,c in R.items()if c})
    sig=tuple(sorted(row.items()))
    if row and sig not in seen:
        seen.add(sig);s.ge('live31.'+k,row)
 def var(key,minus):
    lab=('exchange31',key,minus)
    if lab not in s.k:s.var(lab)
    return s.k[lab]
 @lru_cache(None)
 def cells(r,d,i,j,b,c):
    L=[]
    for u,v in pairs(i,j,r):
        key=canon(r,d,i,j,b,c,u,v)
        if key not in col:
            col[key]=(var(key,0),var(key,1)if b!=c else None)
        l,m=col[key]
        L.append((u,v,l,m))
    return L
 def z(r,d,i,j,b,c):
    R=Counter()
    for u,v,k,l in cells(r,d,i,j,b,c):
        R[k]+=1
        if l is not None:R[l]-=1
    return R
 for i,j in ((1,2),(1,4)):
    M=[a for a in range(16) if not a&(i|j)]
    for d in M:
        near=defaultdict(Counter)
        for r in (1,3,5):
            far=defaultdict(Counter)
            globalmass=Counter()
            for b,c in product(M,repeat=2):
                for u,v,k,l in cells(r,d,i,j,b,c):
                    for h in [k,l]:
                        if h is None:continue
                        near[b,c][h]-=2
                        far[i,u][h]-=2;far[j,v][h]-=2
                        globalmass[h]-=1
            for k in p.caps(s,d|i|j,r):globalmass[k]+=1
            emit('word',globalmass)
            A,B=pr.outside(s,d|i|j,i,j,r)
            U=pr.rr.P if r==1 else [(k,)for k in range(4)]
            for h,table in ((i,A),(j,B)):
                for u,(yes,no)in zip(U,table,strict=True):
                    for g in ((1,6,24) if r==1 else (1,24,120)):
                        R=far[h,u].copy()
                        for k in yes:R[k]+=g
                        for k in no:R[k]+=F(1,g)
                        emit('translated',R)
            for b,c in combinations(M,2):
                for sign in (-1,1):
                    R=z(r,d,i,j,b,b);plus(R,z(r,d,i,j,c,c))
                    plus(R,z(r,d,i,j,b,c),2*sign)
                    emit('phase',R)
        for (b,c),R in near.items():
            for l in (i,j):
                k,f=data[0,d|l,b|l,c|l];R[k]+=f
            emit('near',R)
 # Charge the same variables also at the jointly chosen translated prices.
 case=chk.check(s,read('with30'))
 for old,code in [case]+read('pathrp31'):
    mode,d=old[:2]
    _,T=pr.primary(s,data,old)
    orders=[(i,j,r)for i,j in T for r in p.MODES[mode]]
    for (i,j,r),(prices,*_)in zip(orders,code,strict=True):
        R=pr.farrow(s,d,i,j,r,prices)
        M=[a for a in range(16) if not a&(i|j)]
        for b,c in product(M,repeat=2):
            for u,v,k,l in cells(r,d^i^j,i,j,b,c):
                R[k]-=2
                if l is not None:R[l]-=2
        emit('joint',R)
 n1=len(s.rows)
 def primary(rec):
    R,C=pr.primary(s,data,rec)
    if not C:return
    mode,d=rec[:2]
    for (i,j),M in C.items():
        for r in p.MODES[mode]:
            u=2*p.ad.COST[r]/p.N[r]
            for (b,c),theta in M.items():
                t=i|j
                plus(R,z(r,d^t,i,j,b^t,c^t),u*theta)
    emit('gram',R)
 for rec in plan:primary(rec)
 assert len(s.k)-start==sum((1+(y is not None))for x,y in col.values())
 assert all(type(v)is int and v==1 for v in s.limits[start:])
 print('lifted',len(col),'real exchange cells',len(s.k)-start,'columns',len(s.rows)-n0,'inequalities',Counter(s.tags[n0:]),flush=True)
 return n1
def plans(s):
 case=chk.check(s,read('with30'))
 return [case[0]]+read('path31')
