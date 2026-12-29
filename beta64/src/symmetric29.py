"""Common output prices using sign-symmetric rays on occupied masks.
See symmetric29.md. Search is floating point. The emitted rows are rational.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,product
from math import comb,isqrt
import newbase as nb
import patch28 as H
if not __debug__:raise SystemExit('Assertions required')
S=10**7
t=nb.floor(nb.t[0],10**18)
A=18*t**6
B=18*t**10
D=54*t**11
bits=(1,2,4,8)

@lru_cache(None)
def capacity(n,u,v):
    """Upper mesh point for the larger eigenvalue of the 2 by 2 quotient."""
    if n==0:return Q()
    if n==1:return u
    a=u*(17+n)/18
    d=v*(17+comb(n,2))/18
    r=(a-d)**2+4*u*v*comb(n-1,2)*(n-2)/18**2
    m=isqrt(S*S*r.numerator//r.denominator)
    return (a+d+Q(m+(m*m*r.denominator<S*S*r.numerator),S))/2

def design(rec):
    kind,d,L,prices,x=rec
    assert all(type(i) is int for i in (kind,d,L)) and 0<L<=d<=15 and L&d==L
    assert len(x)==16 and all(type(v) is int and v>=0 for v in x)
    assert all(type(v) is int and v>=0 for v in prices)
    I=[i for i in bits if i&L]
    if kind==0:
        u,v=(Q(x,S) for x in prices)
        assert u+v>0
        for n in range(len(I)+1):
            yield 1,0,n,capacity(n,u,v)
        for i in I:yield 0,i,None,-u*A
        for i,j in combinations(I,2):yield 0,i|j,None,-v*D
    else:
        assert kind==1 and len(I)==2 and len(prices)==3
        assert sum(prices)<=S
        for i in range(16):
            if i&L!=L:assert not x[i]
        P=[Q(18*v,S+17*v) for v in prices]
        yield 1,0,None,Q(1)
        yield 0,L,None,-D
        yield 0,I[0],None,-P[0]*A
        yield 0,I[1],None,-P[1]*A
        yield 1,L,None,-P[2]*B

def row(data,rec):
    kind,d,L,prices,x=rec
    obj=list(design(rec))
    R=Counter()
    for a,b in product(range(16),repeat=2):
        if not x[a]*x[b]:continue
        z=a&b&L
        for f,m,n,c in obj:
            if c and (n is None or n==z.bit_count()) and m&z==m:
                j,w=data[f,d^m,a^m,b^m]
                R[j]+=w*c*x[a]*x[b]
    return nb.norm({j:nb.ceil(v,10**16) for j,v in R.items()})

def append(s,plan):
    data=H.positions(s)
    seen=set()
    for rec in plan:
        R=row(data,rec)
        key=tuple(sorted(R.items()))
        if key and key not in seen:
            s.ge('sym29',R)
            seen.add(key)
    return len(seen)
