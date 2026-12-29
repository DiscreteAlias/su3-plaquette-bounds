"""Higher-character transverse wing supports. All acceptance arithmetic over Q."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
import newbase as nb
import patch28 as wing
import transmono29 as tram
import heavy30 as high
if not __debug__:raise SystemExit('Assertions required')
BITS=(1,2,4,8)
UNIT=10**5
GRID=10**16
COST={r:nb.floor(len(high.SIG[r])*nb.dim(*nb.L[r])**2*nb.lam(nb.L[r])[0]**6,10**20)
      for r in (1,3,5)}

@lru_cache(None)
def ray(X,n,den):
    x=Q(X,UNIT)
    return (x*x-1)*Q(den-1+n,den), 4*x-6+4/(x*x+1)

def row(s,data,rec):
    mode,cells=rec
    assert type(mode)is int and mode in (1,2)
    den,active=(18,(1,)) if mode==1 else (64,(3,5))
    h=sum(COST[r]for r in active)
    A=Counter()
    for k in range(4):
        for r in active:
            for l in high.SIG[r]:
                A[s.sq(l,l,l,l,k)]+=4
        A[s.sq(0,0,0,0,k)]-=4*h
    seen=set()
    for d,a,b,J,X in cells:
        assert all(type(i)is int and 1<=i<=15 for i in (d,a,b,J))
        assert d&a&b&J==J and (d,a,b)not in seen
        seen.add((d,a,b))
        assert type(X)is int and X>=UNIT
        p,g=ray(X,J.bit_count(),den)
        j,w=data[mode,d,a,b]
        A[j]+=p*w
        for i in BITS:
            if i&J:
                j,w=data[0,d^i,a^i,b^i]
                A[j]-=h*g*w
    return nb.norm({j:nb.ceil(v,GRID)for j,v in A.items()if v})

def append(s,plan):
    data=wing.positions(s)
    for rec in plan:
        R=row(s,data,rec)
        assert R
        s.ge('adjacent30',R)
    return len(plan)

def choices(data,x,mode):
    den,active=(18,(1,)) if mode==1 else (64,(3,5))
    h=float(sum(COST[r]for r in active))
    def prob(*idx):
        j,w=data[idx]
        return max(0.,float(x[j])*float(w))
    for d,a,b in product(range(1,16),repeat=3):
        if not d&a&b:continue
        w=prob(mode,d,a,b)
        sources=sorted(((h*prob(0,d^i,a^i,b^i),i) for i in BITS if d&a&b&i),reverse=True)
        p=0.;J=0;L=[]
        for n,(c,i)in enumerate(sources,1):
            p+=c;J|=i
            y=w*(den-1+n)/den
            if p>y+1.e-18:
                optimum,_=tram.best(p,y,min(10000.,4*p/max(y,1e-30)))
                L.append((p,y,J,optimum))
        if L:yield d,a,b,L
