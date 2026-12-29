"""Resolved arm exchange, both temporal ends and common output prices.

Only discovery uses floating point. Each stored support is an integer plan.
See leap30.md for the conventions and hypotheses.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product,combinations,combinations_with_replacement
import newbase as nb
import rows26 as rr
import rotate29 as rot
if not __debug__:raise SystemExit('Enable assertions')
GRID=10**10
TH=3*rot.T**2
PAIR=tuple(combinations_with_replacement(range(4),2))
SKEW=tuple(combinations(range(10),2))
BAR=(0,2,1,3)

@lru_cache(None)
def parameters(mode):
    assert type(mode)is int and mode in (1,2,3)
    if mode==3:
        # Lower energy charge 1.9 on the coarsened higher alphabet.
        assert min(nb.E[3:])>Q(19,10)
        g=rot.G2
        v=(Q(0),Q(1),Q(1),Q(19,10))
    else:
        g=rot.G1
        v=tuple(a/g for a in rr.gaps[:4])
        assert v[0]==0 and v[1]==1 and min(rr.gaps[3:])==rr.gaps[3]
        if mode==2:v=tuple(v[BAR[i]]for i in range(4))
    h=[(v[i]+v[j])/2+g*v[i]*v[j]/(2*TH) for i,j in PAIR]
    return g,tuple((x*GRID)//1 for x in h)

def support(mode,code):
    """Check the ten 4 by 4 matrix supports with strictly positive pivots."""
    g,f=parameters(mode)
    assert len(code)==55 and all(type(a)is int for a in code)
    Z=code[:10]
    K=[[0]*10 for _ in PAIR]
    for (i,j),a in zip(SKEW,code[10:],strict=True):
        K[i][j]=a;K[j][i]=-a
    for i,t in enumerate(f):
        H=[[0]*4 for _ in range(4)]
        for k,(a,b) in enumerate(PAIR):
            H[a][b]=H[b][a]=K[i][k]-Z[k]+(t if k==0 else 0)
        assert rr.pd(H)
    P=[[Q()]*4 for _ in range(4)]
    for z,(a,b) in zip(Z,PAIR):
        P[a][b]=P[b][a]=2*TH*g*Q(z,GRID)
    P[0][0]+=TH**2
    return P

@lru_cache(None)
def outputs(n,i,j,mode):
    assert mode in (1,2,3) and n in (3,6) and 0<=i<n and 0<=j<n
    signs=(1,2) if mode==3 else (mode,)
    return tuple(((a,b,h),w/len(signs)**2)
                 for h in signs for a,b,w in rot.dest(n,i,j,h))

def exchange_row(s,rec):
    _,site,prices,inputs=rec
    n,col,*_=rot.indices(s,site,0,0)
    C={}
    for a,b,h,c in prices:
        assert all(type(x)is int for x in (a,b,h,c))
        assert 0<=a<=n and 0<=b<=n and h in (1,2) and c>0
        assert (a,b,h) not in C
        C[a,b,h]=c
    R=Counter()
    for (a,b,h),c in C.items():R[col(a,b,h,h)]+=c
    seen=set()
    for i,j,mode,code in inputs:
        assert all(type(x)is int for x in (i,j,mode)) and (i,j) not in seen
        seen.add((i,j))
        W=outputs(n,i,j,mode)
        assert all(key in C for key,w in W)
        S=sum(w/C[key] for key,w in W)
        P=support(mode,code)
        for a,b in product(range(n+1),repeat=2):
            R[col(i,j,a,b)]-=P[min(a,3)][min(b,3)]/S
    return nb.norm({k:nb.ceil(v,10**8) for k,v in R.items()})

def grams(s):
    # Same incidence as the axial and seam tests of the signed table.
    from law21 import configs
    return list(configs(s.k))

def gramrow(table,rec):
    _,j,x=rec
    assert type(j)is int and 0<=j<len(table)
    name,M=table[j]
    assert len(x)==len(M) and all(type(a)is int for a in x)
    R=Counter()
    I=[(k,a) for k,a in enumerate(x)if a]
    for i,a in I:
        for j,b in I:R[M[i][j]]+=a*b
    return nb.norm(R)

def append(s,plan):
    table=None
    seen=set()
    for rec in plan:
        kind=rec[0]
        if kind=='g':
            if table is None:table=grams(s)
            row=gramrow(table,rec)
            tag='arm30.'+table[rec[1]][0]
        else:
            assert kind=='e'
            row=exchange_row(s,rec)
            tag='swap30.'+rot.SITES[rec[1]][0]
        key=tuple(sorted(row.items()))
        if key and key not in seen:
            seen.add(key)
            s.ge(tag,row)
    return len(seen)


def locations(s):
    seen=set()
    for site,(_,u,v,n) in enumerate(rot.SITES):
        _,col,*_=rot.indices(s,site,0,0)
        k=col(0,0,0,0)
        if k in seen:continue
        seen.add(k)
        yield site,n,col

def records(s,x):
    import numpy as np
    for site,n,col in locations(s):
        for i,j in product(range(n),repeat=2):
            q=x[col(i,j,0,0)]
            if q<1.e-11:continue
            p=np.zeros((4,4))
            for a,b in product(range(n+1),repeat=2):
                p[min(3,a),min(3,b)]+=x[col(i,j,a,b)]
            for mode in (1,2,3):
                W=outputs(n,i,j,mode)
                vals=np.array([x[col(a,b,h,h)] for (a,b,h),w in W])
                weights=np.array([float(w)for _,w in W])
                cost=(np.sqrt(vals*weights).sum())**2
                # A generous filter for selecting local trials. No validity use.
                if cost>float(TH**2)*q*2.1:continue
                yield (site,i,j,mode),p,cost,W,vals,weights
