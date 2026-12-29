"""Mixed vacuum and occupied reserve on axial tests. See reserve31.md."""
from crossings import ANTI, SINGLET
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product,combinations
import occupied28 as oc
import retained28 as rt
import adjacent30 as ad
import newbase as nb
if not __debug__:raise SystemExit('Enable assertions')

def best(L,H,g,base,off,tilt):
    # Normalize each available support to unit demand and minimize its
    # squared output cost over segments of normalized supports.
    if L==0:return base*base/H
    opts=[(F(0),1/base),(1/g,1/g),((1+off)/tilt,off/tilt)]
    def dot(u,v):return L*u[0]*v[0]+H*u[1]*v[1]
    loss=min(dot(o,o)for o in opts)
    for u,v in combinations(opts,2):
        w=(v[0]-u[0],v[1]-u[1])
        a=dot(w,w);b=-dot(u,w)
        if 0<b<a:loss=min(loss,dot(u,u)-b*b/a)
    return 1/loss

@lru_cache(None)
def costs(k,q):
    a,b,c=q
    assert all(type(v)is int and v>=0 for v in q)and c>0
    if k==1:
        vac=b*ad.COST[1]+c*(ad.COST[3]+ad.COST[5])
        t=nb.t[0];six=oc.six;eight=oc.eight
        plus=best(1/(3*b*t)if b else 0,2/(3*c*six),3*t*t,2*six,F('.06'),ANTI)
        minus=best(F(1,9*a)if a else 0,8/(9*c*eight),3*t*t,8*eight/3,F('.05'),SINGLET)
        occ=nb.floor(plus+minus,10**20)
        assert occ>=oc.coefficients(q)
    else:
        assert k==2
        vac=sum(v*u for v,u in zip(q,rt.charges(2)))
        occ=oc.two(q)
    return vac,occ
def row(data,rec):
    d,I,q,U,V,C=rec
    assert type(d)is type(I)is int and 1<=d<=15 and I and d&I==I and I.bit_count()in (1,2)
    assert len(q)==3 and all(type(v)is int and v>=0 for v in q) and q[2]>0
    A=[i for i in range(16)if i&I==I];n=len(A)
    assert len(C)==n and all(len(c)==n and all(type(u)is int and u>=0 for u in c)for c in C)
    assert all(len(T)==n and all(len(t)==n and all(type(u)is int for u in t)for t in T)for T in (U,V))
    w=costs(I.bit_count(),tuple(q));R=Counter()
    for i,a in enumerate(A):
        for j,b in enumerate(A):
            p=C[i][j];assert p==C[j][i]
            if p:
                for g,v in enumerate(q):
                    m,c=data[g,d,a,b]
                    R[m]+=p*v*c
            for g,T in enumerate((U,V)):
                h=sum(x*y for x,y in zip(T[i],T[j]))
                if h==0:continue
                assert p
                m,c=data[g,d^I,a^I,b^I]
                R[m]-=c*w[g]*(2*h-F(h*h,p))
    return nb.norm({j:nb.ceil(q,10**12)for j,q in R.items()if q})
def append(s,plan):
    data=ad.wing.positions(s)
    for rec in plan:
        r=row(data,rec);assert r
        s.ge('reserve31.'+str(rec[1].bit_count()),r)
    return len(plan)

def sites(k):
    # Dihedral and simultaneous arm symmetries recover all other sites.
    D=(1,)if k==1 else (3,5)
    for I,d in product(D,range(1,16)):
        if I&d!=I:continue
        if I==1 and d&8 and not d&2:continue
        if I==3 and d&8 and not d&4:continue
        if I==5 and d&8 and not d&2:continue
        yield d,I
def prices(k):
    yield (0,0,1)
    for c in (1,4,12,30,100):
        for a,b in [(1,0),(0,1),(1,1),(1,3),(3,1)]:yield a,b,c
def table(data,x):
    import numpy as np
    W=np.zeros((3,16,16,16))
    for key,(j,c)in data.items():W[key]=max(1.e-23,x[j]*float(c))
    return W
