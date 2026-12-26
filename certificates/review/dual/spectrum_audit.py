"""Independent beta-six constants via the shifted Weyl alternant on a weight lattice."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
from math import factorial,ceil

LABELS=((0,0),(1,0),(0,1),(2,0),(0,2),(1,1))
GAINS=((Q(2965,10000),Q(5935,10000)),(Q(3634,10000),Q(7063,10000)),(Q(1),Q(1)),(Q(0),Q(1)))
LOW6=Q(5121516,10**8)
LOW2=Q(1071198,10**6)
def dim(r):
    x,y=r
    return (x+1)*(y+1)*(2+x+y)//2

def step(r,sign):
    p,q=r[::sign]
    for a,b in ((p+1,q),(p-1,q+1),(p,q-1)):
        if min(a,b)>=0:yield (a,b)[::sign]

@lru_cache(None)
def spectrum():
    # Multiply the Weyl alternant by (chi_3 + chi_3bar)^n before extracting
    # positive shifted dominant weights. No fusion recurrence is used here.
    N=55
    den=factorial(N)
    A,M=Counter(),Counter()
    poly={}
    for x,y,z in permutations((2,1,0)):
        poly[x-y,y-z]=(x-y)*(y-z)*(x-z)//2
    for n in range(N+1):
        new=Counter()
        factor=den//factorial(n)
        for (p,q),v in poly.items():
            if not v:continue
            if min(p,q)>0:
                assert v>0
                A[p-1,q-1]+=v*factor
                M[p-1,q-1]+=n*v*factor
            for x,y in ((1,0),(0,1),(-1,1),(1,-1),(-1,0),(0,-1)):
                new[p+x,q+y]+=v
        poly=new
    # Each multiplicity is at most 6^n, then a geometric remainder.
    tail=Q(6**(N+1),N+1)/(1-Q(6,N+2))
    tailM=Q(6**(N+1),1)/(1-Q(6,N+1))
    tlo=A[1,0]/(3*(A[0,0]+tail))
    thi=(A[1,0]+tail)/(3*A[0,0])
    dlo=M[1,0]/(6*(A[1,0]+tail))-thi
    dhi=(M[1,0]+tailM)/(6*A[1,0])-tlo
    assert Q('.422531739649983468165')<tlo<thi<Q('.422531739649983468166')
    assert Q('.153551738928099163997')<dlo<dhi<Q('.153551738928099163998')
    assert LOW2<6*tlo**2 and LOW6<9*tlo**6
    cost=(0,10000,10000,20921,20921,19436,29921)
    for d in range(1,12):
        for j in range(d+1):
            r=d-j,j
            # Cost test for every representation up to degree 11.
            gap=M[r]/(6*(A[r]+tail))-thi
            if d>1:assert gap/dhi>Q(cost[LABELS.index(r) if r in LABELS else 6],10000)
            directed=min(sum(A[x] for x in step(r,s))for s in (1,-1))/(A[r]+tail)
            assert directed>3*thi*(1+GAINS[0][int(d>1)])
            assert gap/thi>GAINS[1][int(d>1)]
    assert (2-thi)/dhi>Q(cost[6],10000)
    assert 2/thi-1>GAINS[1][1]
    C=3*thi*(1+GAINS[0][1])
    for k in range(3):
        assert Q((12-k)*(11-k)*factorial(k),factorial(k+4))*(k+4-C)>C-k
    return tlo,dlo,A,tail

@lru_cache(None)
def channels(i,sign,coarse):
    r=LABELS[i]
    t,dt,A,tail=spectrum()
    out=[]
    for s in step(r,sign):
        w=Q(dim(s)**2,3*dim(r)**2)
        lo=hi=w
        if s not in (r,r[::-1]):
            lo=w*A[r]/(A[s]+tail)
            hi=w*(A[r]+tail)/A[s]
        assert ceil(lo*10**7)==ceil(hi*10**7)
        target=LABELS.index(s) if s in LABELS else 6
        out.append((min(target,3) if coarse else target,Q(ceil(hi*10**7),10**7)))
    return out

def energy(d):
    k,e,a,c,t,n=d
    R=Counter({k['floor',]:10000})
    for key,j in k.items():
        if j in t:R[j]-=t[j]*(0,10000,10000,20921,20921,19436,29921)[key[0]]
    row={j:v for j,v in R.items() if v}
    assert row in e and c=={k['y',]:10000}
    assert any(label=='energy' and r=={**c,k['floor',]:-10000} for r,label in zip(a,n))
    return spectrum()[:2]
