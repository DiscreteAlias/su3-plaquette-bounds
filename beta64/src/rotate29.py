"""Both-end space/time exchange. See reflection29.md for the proof.

The plan is data only. Its ordering is the 480 rows26.locations() locations
followed by four one-sided vacancy counts. All certificates use integers.
Float calculations in generate only select supports and candidates.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import sqrt
import rows26 as rr
import newbase as nb

if not __debug__:
    raise SystemExit("Assertions required")
SITES=tuple(rr.locations())+tuple(('sq',k,None,6) for k in range(4))
assert len(SITES)==484
UNIT=10**9
ROUND=10**16
T=nb.floor(nb.t[0],10**18)
TP=nb.floor(nb.tp[0],10**18)
ETA=nb.floor(TP/nb.t[1]**2,10**18)
G1=Q(15344,100000)         # directed gap, review26geometry
G2=3*TP                    # mean gap, energy charge >=1
BASE=18*T**6
assert T>0 and ETA>0 and 0<G1<G2
# Codes 0,1,2,3 denote symmetric ray, positive sign, negative sign, mean.
def indices(s,site,i,j):
    assert type(site) is int and 0<=site<len(SITES)
    kind,g,h,n=SITES[site]
    assert all(type(k) is int and 0<=k<n for k in (i,j))
    def col(x,y,a,b):
        if kind=='sq':
            return s.sq(x,y,a,b,g)
        return s.k[rr.key(kind,x,y,a,b,g,h)]
    q=col(i,j,0,0)
    r=[col(i,j,0,b) for b in range(1,n+1)]
    d=[col(i,j,a,b) for a,b in product(range(1,n+1),repeat=2)]
    return n,col,q,r,d

@lru_cache(None)
def dest(n,i,j,sig):
    assert sig in (1,2) and n in (3,6)
    dual=(0,2,1,3) if n==3 else (0,2,1,4,3,5,6)
    def tr(x):
        return x if sig==1 else dual[x]
    return [(tr(a),tr(b),p[1]) for (a,b),p in
            sorted(rr.weights(n,tr(i),tr(j)).items())]

def upper(n,col,i,j,sig):
    return [(col(a,b,sig,sig),price) for a,b,price in dest(n,i,j,sig)]

def dual(code,b):
    """M + b Z >= -A q + L r - B d. Recompute using exact arithmetic."""
    assert len(code)==3 and all(type(k) is int and k>0 for k in code)
    u,v,g=(Q(k,UNIT) for k in code)
    assert u>=1 and b>=0
    h=u-1
    k=u*v
    common=(h+g*k)/(4*(1+b+h+k))
    return h*common,k/(1+v),k*common/g

def normalized(dic):
    return nb.norm({j:nb.ceil(w,ROUND) for j,w in dic.items()})

def row(s,rec):
    site,i,j,mode,code,price=rec
    assert type(mode) is int and 0<=mode<=3
    n,col,q,r,d=indices(s,site,i,j)
    R=Counter()
    if mode==0:
        assert (i,j)==(0,0) and price==[]
        R[col(1,1,1,1)]+=1
        R[col(2,2,2,2)]+=1
        R[q]-=BASE
        coef=2*ETA*BASE
        b=ETA/2
    else:
        signs=[mode] if mode!=3 else [1,2]
        A=[item for sig in signs for item in upper(n,col,i,j,sig)]
        assert len(price)==len(A) and all(type(a) is int and a>0 for a in price)
        R[q]-=len(signs)*3*T*T
        for (j0,w),p in zip(A,price):
            a=Q(p,UNIT)
            R[q]+=a
            R[j0]+=w/(4*a)
        coef=G1 if mode!=3 else 2*G2
        b=Q(0)
    A,L,B=dual(code,b)
    R[q]+=coef*A
    for j0 in r:R[j0]-=coef*L
    for j0 in d:R[j0]+=coef*B
    return normalized(R)


def append(s,plan):
    seen=set()
    for rec in plan:
        R=row(s,rec)
        k=tuple(sorted(R.items()))
        if k and k not in seen:
            s.ge('rot29',nb.norm(R))
            seen.add(k)
    return len(seen)
