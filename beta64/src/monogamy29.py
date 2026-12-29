"""Joint vacuum demands on wing cells, with exact coherent square marginals.

All numbers in the plan are proposals. Each row is reconstructed over Q.
The plan may use a common nonnegative coefficient and a signed Gram
multiplier on the eight masks of each face's three spectator arms.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product,combinations
from math import sqrt
import patch28 as H
import newbase as nb

if not __debug__:raise SystemExit('Enable assertions')
SCALE=10**7
GAP=tuple(map(Q,('0','.15344','.21632','.31050')))
MASK=tuple(product(range(2),repeat=3))
BITS=(1,2,4,8)

def positions(d,i):
    """The three x-parallel neighbours following i in circular order."""
    start=BITS.index(i)
    return tuple(int(bool(d&BITS[(start+j)%4]))for j in (1,2,3))

def exteriors(s,d,i):
    g=positions(d,i)
    for h in MASK:
        def col(e,c,a,b):return s.k[H.key('R',e,c,a,b,g,h)]
        yield col(1,1,1,1),col(0,0,0,0),[[col(0,0,a,b)for a in range(4)]for b in range(4)]

def cells(I):
    return [(a,b)for a in range(16)for b in range(a,16)if a&b&sum(I)]

def alphabet(i):
    return [a for a in range(16)if a&i]

def price(s,data,rec):
    d,I,u,alpha,G,sp,z=rec
    assert type(d)is int and 1<=d<=15 and 1<=len(I)<=4
    assert all(type(i)is int and i in BITS and d&i for i in I)and I==sorted(set(I))
    assert len(alpha)==len(I)==len(G)==len(sp)
    assert type(u)is int and u in (0,1)
    assert len(z)==len(cells(I))and all(type(x)is int and x>=0 for x in z)
    t=nb.floor(nb.t[0],10**16)
    theta=3*t*t
    row=Counter()
    C={}
    for i,A,V,L in zip(I,alpha,G,sp):
        assert type(A)is int and A>=0
        assert len(V) in (0,8)and all(len(v)==8 and all(type(x)is int for x in v)for v in V)
        assert len(L)==8
        alpha0=Q(A,SCALE)
        for (m,q,g),pair in zip(exteriors(s,d,i),L):
            row[m]+=2*u
            if not pair:continue
            a,b=pair
            assert type(a)is int and type(b)is int and a>0
            r,c=Q(a,SCALE),Q(b,SCALE)
            h=4*t*alpha0
            row[q]+=h*r
            for k,idx in enumerate(g):
                weight=h*(c*c/(r+GAP[k])-2*c*int(k==0))
                for j in idx:row[j]+=weight
        J=alphabet(i)
        for a,b in combinations(J+[None],2):
            if b is None:b=a
            if V:
                g=sum(x*y for x,y in zip(V[J.index(a)],V[J.index(b)]))
            else:g=0
            C[i,a,b]=alpha0+Q(g,SCALE**2)
    for (a,b),extra in zip(cells(I),z):
        w=Q(extra,SCALE)
        q=u+w
        active=[i for i in I if a&b&i]
        n=len(active)
        r=1+(a!=b)
        j,scale=data[1,d,a,b]
        row[j]+=r*scale*w*Q(8+n,9)
        for i in active:
            m=C[i,a,b]
            if not m:continue
            assert q>0
            j,scale=data[0,d^i,a^i,b^i]
            row[j]+=r*scale*(2*m*m/q-4*t*theta*m)
    # Rounding each final column upward only weakens the implication.
    return nb.norm({j:nb.ceil(c,10**14)for j,c in row.items() if c})

def append(s,plan):
    data=H.positions(s)
    for rec in plan:
        r=price(s,data,rec)
        assert r
        s.ge('mono29',r)

def spatial(values,indices):
    m,q,g=indices
    p=[sum(float(values[j])for j in idx) for idx in g]
    v=float(values[q])
    if p[0]<=v or v<=0:return [],0.
    lo,hi=0.,100.
    G=list(map(float,GAP))
    for step in range(30):
        z=(lo+hi)*.5
        den=[1/(z+a)for a in G]
        c=p[0]/sum(a*b for a,b in zip(p,den))
        if c*c*sum(a*b*b for a,b in zip(p,den))>v:lo=z
        else:hi=z
    gain=c*p[0]-z*v
    if gain<1e-15:return [],0.
    return [max(1,round(z*SCALE)),round(c*SCALE)],gain
