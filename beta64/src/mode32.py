"""Single-path reductions retaining nonconstant Fourier blocks."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import newbase as nb
import rotate29 as rot
if not __debug__: raise SystemExit("enable assertions")
K=10**6
SCALE=10**19

def prices(r,n):
    assert type(r)is type(n)is int and n in (3,6) and r in (1,3,5) and r<n
    # K_r(G) = v(G) D_{bar r}(G). The S block after scalar
    # normalization has eigenvalues lambda_J/lambda_S,
    # J contained in r times S. Use conjugation-independent minima.
    h=nb.lam(nb.L[r])[0]
    w=[Q(1)]
    for t in range(1,n):
        m=sum(nb.L[t])+sum(nb.L[r])
        a=min(nb.lam((j,k-j))[0]for k in range(m+1)for j in range(k+1))
        w.append(nb.floor(a/(nb.lam(nb.L[t])[1]*nb.lam(nb.L[r])[1]),SCALE))
    w.append(Q(0))
    assert all(k>=0 for k in w)
    return tuple(w),nb.floor(h**4,SCALE)
prices=lru_cache(None)(prices)
def row(s,record):
    site,r,U,B,mask=record
    assert all(type(q)is int for q in record)
    assert site in range(len(rot.SITES)) and U>0 and B>0
    n,col,*_=rot.indices(s,site,0,0)
    assert 0<mask<(1<<n) and (mask&1)==1
    v,h=prices(r,n)
    u,b=Q(U,K),Q(B,K)
    w=[1-u*v[i] if (mask>>i)&1 else Q(1) for i in range(n+1)]
    c=h/((1+1/b)*u*u)
    t=nb.bar[r]
    R=Counter({col(0,t,t,t):1})
    for i,j in product(range(n+1),repeat=2):
        R[col(r,0,i,j)]+=c*((1+b)*w[i]*w[j]-int(i==j==0))
    return nb.norm({k:nb.ceil(q,SCALE) for k,q in R.items()})
def append(s,plan):
    for rec in plan:
        R=row(s,rec)
        assert R
        s.ge('mode32.'+str(rec[1])+'.'+rot.SITES[rec[0]][0],R)
    return len(plan)
