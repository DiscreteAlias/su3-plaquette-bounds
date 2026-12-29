"""Resolved two-end prices at nonvacant matched arms.
See leap30.md, final section. Floating point only proposes prices.
"""
from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
from math import prod
import leap30 as lp
from leap30 import nb,rot,rr,GRID,TH
from corners27 import tensor
if not __debug__:raise SystemExit('Enable assertions')
PAIR=tuple(combinations_with_replacement(range(3),2))
SKEW=tuple(combinations(range(6),2))
BAR=(0,2,1,4,3,5,6)

@lru_cache(None)
def info(n,i,j,h,mode):
    assert all(type(z)is int for z in (n,i,j,h,mode))
    assert i in range(3) and j in range(3) and h in (1,2) and mode in (1,2,3)
    assert n in (3,6)
    w=(i,h,j,h)
    signs=(mode,)if mode!=3 else (1,2)
    # Resolve the whole corner sector before taking a maximum. Dualization
    # preserves the (singlet, octet) or (fundamental, sextet) order.
    out={}
    for sign in signs:
        tr=lambda z:z if sign==1 else BAR[z]
        F,M=tensor(tuple(map(tr,w)))
        for a,v in enumerate(F):
            f=tuple(map(tr,v))
            ratio=(nb.t[1]/len(signs))**2*prod(
                nb.lam(nb.L[r])[1]/nb.lam(nb.L[t])[0] for r,t in zip(w,f))
            key=tuple(min(n,r)for r in f)
            vals=out.setdefault(key,[Q()]*len(M))
            assert len(vals)==len(M)
            for k,m in enumerate(M):vals[k]+=m[a]*ratio
    keys=sorted(out)
    vals=[tuple(nb.ceil(t,10**16) for t in out[key]) for key in keys]
    return keys,tuple(zip(*vals))

@lru_cache(None)
def shape(h,mode):
    # Bins 0, requested fundamental, everything else.
    if mode==3:g,v=rot.G2,(0,1,1)
    else:
        g=rot.G1
        v=(0,rr.gaps[1 if h==mode else 2]/g,rr.gaps[2 if h==mode else 1]/g)
    f=tuple(((Q(v[i]+v[j],2)+g*v[i]*v[j]/(2*TH))*GRID)//1 for i,j in PAIR)
    return g,f

def demand(h,mode,code):
    Z=[[Q()]*3 for _ in range(3)]
    if code:
        assert len(code)==21 and all(type(t)is int for t in code)
        g,f=shape(h,mode)
        K=[[0]*6 for _ in range(6)]
        for (i,j),v in zip(SKEW,code[6:],strict=True):
            K[i][j]=v;K[j][i]=-v
        for t,u in enumerate(f):
            M=[[0]*3 for _ in range(3)]
            for k,(i,j)in enumerate(PAIR):
                M[i][j]=M[j][i]=K[t][k]+u*int(i==j==1)-code[k]
            assert rr.pd(M)
        for k,(i,j)in enumerate(PAIR):
            Z[i][j]=Z[j][i]=2*TH*g*Q(code[k],GRID)
    Z[1][1]+=TH**2
    return Z

def part(t,h):return 0 if not t else 1 if t==h else 2

def row(s,rec):
    site,i,j,h,mode,code,c=rec
    n,col,*_=rot.indices(s,site,i,j)
    keys,W=info(n,i,j,h,mode)
    assert len(c)==len(keys)and all(type(t)is int and t>0 for t in c)
    S=max(sum(v/t for v,t in zip(w,c))for w in W)
    R=Counter()
    for (A,a,B,b),t in zip(keys,c):R[col(A,B,a,b)]+=t
    P=demand(h,mode,code)
    for a,b in product(range(n+1),repeat=2):
        R[col(i,j,a,b)]-=P[part(a,h)][part(b,h)]/S
    return nb.norm({j:nb.ceil(t,10**8) for j,t in R.items()})

def append(s,plan):
    seen=set()
    for rec in plan:
        R=row(s,rec)
        key=tuple(sorted(R.items()))
        if key and key not in seen:
            seen.add(key)
            s.ge('occupiedSwap30.'+rot.SITES[rec[0]][0],R)
    return len(seen)


def records(s,x):
    import numpy as np
    seen=set()
    groups={}
    for site,n,col in lp.locations(s):
        for i,j,h in product(range(3),range(3),(1,2)):
            src=col(i,j,h,h)
            if x[src]<1.e-11:continue
            p=np.zeros((3,3))
            for a,b in product(range(n+1),repeat=2):
                p[part(a,h),part(b,h)]+=x[col(i,j,a,b)]
            for mode in (1,2,3):
                k=src,(mode==h),(mode==3)
                if k in seen:continue
                seen.add(k)
                keys,_=info(n,i,j,h,mode)
                y=[x[col(A,B,a,b)]for A,a,B,b in keys]
                groups.setdefault((n,i,j,h,mode),[]).append((site,p,y))
    for (n,i,j,h,mode),L in groups.items():
        _,W=info(n,i,j,h,mode)
        M=np.array(W,float)
        y=np.array([y for site,p,y in L]).T
        z=np.ones((len(M),len(L)))/len(M)
        for _ in range(70):
            c=np.sqrt((M.T@z)/y.clip(1.e-22)).clip(1.e-12)
            z*=M@(1/c)
            z/=z.sum(axis=0)
        c=c/c.max(axis=0)
        c=np.maximum(1.e-10,c)
        cost=(M@(1/c)).max(axis=0)*(y*c).sum(axis=0)
        for m,(site,p,vals) in enumerate(L):
            if cost[m]>float(TH**2)*p[1,1]*1.7:continue
            prices=np.rint(1.e10*c[:,m]).clip(1).astype(np.int64).tolist()
            yield [site,i,j,h,mode],p,cost[m],prices
