"""Two-ended real character insertions, priced over disjoint corner sectors.
Replay uses rational prices and outward spectral bounds. Discovery only uses floats.
"""
from collections import Counter
from itertools import product
from functools import lru_cache
from fractions import Fraction as F
import newbase as nb
import rotate29 as rot
if not __debug__:raise SystemExit('Assertions required')
ETA={1:rot.ETA,3:F(64882,100000),5:F(60141,100000)}
MARKS=tuple(product(range(6),repeat=2))
SIG={1:(1,2),3:(3,4),5:(5,)}
SCALE=10**10
GRID=10**17

def check_gaps():
    # The adjoint tail needs the inherited directed baseline a_+,a_- >= 3t.
    c=nb.B/6
    h=6
    assert c>0 and 3*nb.t[0]*h/(2*c)-1>nb.alpha(nb.L[5])[1]*(1+ETA[5])
    assert h>1+2*c
    assert (h*h-2*h)/(4*c*c)-h/(2*c)>nb.alpha(nb.L[3])[1]*(1+ETA[3])
    for j in range(1,h):
        for a in range(j+1):
            v=a,j-a
            for r in (3,5):
                z=sum(m*nb.C[w] for k in SIG[r] for w,m in nb.fusion(v,nb.L[k]).items())
                assert z>len(SIG[r])*nb.alpha(nb.L[r])[1]*(1+ETA[r])*(nb.C[v]+nb.tail)
check_gaps()

@lru_cache(None)
def factor(r):
    return nb.floor((len(SIG[r])*nb.dim(*nb.L[r]))**2*nb.lam(nb.L[r])[0]**4,GRID)

@lru_cache(None)
def step(i,k):
    p=nb.L[i];r=nb.L[k]
    A=Counter()
    for v,m in nb.fusion(p,r).items():
        A[nb.coarse(v)]+=F(m*nb.dim(*v),nb.dim(*p)*nb.dim(*r))*nb.lam(p)[1]/nb.lam(v)[0]
    return tuple((v,nb.ceil(w,GRID))for v,w in sorted(A.items()))

@lru_cache(None)
def costs(r,i,j):
    return tuple(((a,b,k),nb.ceil(v*w,GRID))for k in SIG[r] for a,v in step(i,k)for b,w in step(j,k))

def site(s,k):
    assert type(k)is int and 0<=k<20
    if k<4:return lambda i,j,a,b:s.sq(i,j,a,b,k)
    tag,g,h,n=rot.SITES[k-4]
    assert tag=='seven'and n==6
    return lambda i,j,a,b:s.k[rot.rr.key(tag,i,j,a,b,g,h)]

def armset(col,i,j):
    return col(i,j,0,0),[col(i,j,0,b)for b in range(1,7)], [col(i,j,a,b) for a,b in product(range(1,7),repeat=2)]

def row(s,rec):
    # [site,real character family,[ [i,j,rotation parameters], ... ], [prices in output-key order]]
    k,r,inputs,prices=rec
    assert type(r)is int and r in SIG and inputs
    col=site(s,k)
    seen=set()
    for i,j,code in inputs:
        assert type(i)is int and type(j)is int and (i,j)in MARKS and (i,j)not in seen
        seen.add((i,j))
    outputs=sorted({u for i,j in seen for u,_ in costs(r,i,j)})
    assert len(outputs)==len(prices) and all(type(w)is int and w>0 for w in prices)
    price={u:F(w,SCALE) for u,w in zip(outputs,prices)}
    A=Counter()
    for (a,b,l),w in price.items():A[col(a,b,l,l)]+=w
    for i,j,code in inputs:
        v=factor(r)/sum(w/price[u]for u,w in costs(r,i,j))
        v=nb.floor(v,GRID)
        q,y,z=armset(col,i,j)
        A[q]-=v
        if code:
            d,e,f=rot.dual(code,ETA[r]/2)
            m=2*ETA[r]*v
            A[q]+=m*d
            for t in y:A[t]-=m*e
            for t in z:A[t]+=m*f
    return nb.norm({j:nb.ceil(v,GRID) for j,v in A.items() if v})

def append(s,plan):
    for rec in plan:
        R=row(s,rec)
        assert R
        s.ge('heavy30',R)
    return len(plan)
