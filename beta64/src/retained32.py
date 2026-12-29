"""One-end high-branch comparisons keeping the rotated-constant slice."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
import swap31 as sw
import newbase as nb
K=10**7
if not __debug__:raise SystemExit("Enable assertions")
def event(s,m,g,h,j):
    n=3 if m else 6
    C=sw.cols(s,m,g,h)
    p=lambda a,b:s.k[sw.old.key(sw.tags[m],2-j,0,a,b,g,h)]
    assert C[j]==p(0,0)
    return C[j],C[2+j],tuple(tuple(p(a,b)for a,b in product(range(n+1),repeat=2)if bool(a)+bool(b)==t)for t in range(3))
@lru_cache(None)
def options(j):
    assert j in (0,1)
    low=(Q(1,3),Q(1))[j]*nb.t[0]**2
    high=(Q(8,3),Q(2))[j]*nb.t[0]**2
    L=[(Q(0),Q(1),sw.high[j],high)]
    L.extend((Q(1),g,l,low+g*high)for l,g in sw.Q[j])
    return tuple((a,b,c,max(0,nb.floor(d-c,10**19)))for a,b,c,d in L)
def form(s,m,g,h,j,z):
    mode,U,B,A,T=z
    assert all(type(q)is int for q in z) and 0<=mode<len(options(j)) and min(U,B,A,T)>0
    p,y,cells=event(s,m,g,h,j)
    a,b,l,gain=options(j)[mode]
    u,d,r,t=(Q(k,K)for k in (U,B,A,T))
    H=Counter({p:l-a*r/2,y:-a*sw.A[j]/(2*r)})
    if gain:
        H[p]+=gain*(1-d/2)/u
        for k,J in enumerate(cells):
            coef=gain*(1-u)**(2-k)/(2*u*d)
            for i in J:H[i]-=coef
    Z=Counter({i:2*t*c/(b*sw.B[j])for i,c in H.items()})
    Z[p]-=t*t/sw.B[j]
    return Z
def row(s,rec):
    m,k,l,selected,supports=rec
    assert type(selected)is int and selected in (0,1,2)
    sites=sw.sites(m,k,l)
    R=Counter()
    seen=set()
    for site,j,z in supports:
        assert type(site)is type(j)is int and 0<=site<len(sites) and j in (0,1)
        assert (site,j)not in seen
        seen.add((site,j))
        g,h=sites[site]
        Z=form(s,m,g,h,j,z)
        for i,c in Z.items():R[i]-=c
    if selected==2:
        assert m in (1,2) and {i for i,j in seen}=={supports[0][0]}
        g,h=sites[supports[0][0]]
        R[sw.cols(s,m,g,h)[4]]+=1
    else:
        assert {j for i,j in seen}=={selected}
        R[sw.cols(s,0,k,l)[4+selected]]+=1
    return nb.norm({j:nb.ceil(v,10**17)for j,v in R.items()if v})
def append(s,plan):
    for rec in plan:
        R=row(s,rec)
        assert R
        s.ge('retained32.'+('octet','sextet','merged')[rec[3]],R)
    return len(plan)
