"""A second bond reflection, with the complete three wings as half labels.

For x >= 1, G(x)=x^2-1-(x-1)^4/(x^2+1)=4*x-6+4/(x*x+1).
The recorded coefficient of a selected source is 18*t^6 G(x), that of the
corresponding output is (x^2-1)*(8+number of selected faces)/9.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import newbase as nb
import patch28 as H
if not __debug__:raise SystemExit('Enable assertions')
SCALE=10**6
BITS=(1,2,4,8)

def price(s,data,rec):
    # Each stored ordered target is used once. These rows need no assumption
    # that the proposed weights are invariant under any wing symmetry.
    seen=set()
    h=18*nb.floor(nb.t[0],10**16)**6
    R=Counter()
    for k in range(4):
        R[s.sq(1,1,1,1,k)]+=8
        R[s.sq(0,0,0,0,k)]-=4*h
    for d,a,b,I,X in rec:
        assert all(type(i)is int and 1<=i<=15 for i in (d,a,b,I))
        assert type(X)is int and X>=SCALE
        assert d&a&b&I==I
        key=(d,a,b)
        assert key not in seen
        seen.add(key)
        x=Q(X,SCALE)
        gain=4*x-6+4/(x*x+1)
        assert gain==x*x-1-(x-1)**4/(x*x+1)>=0
        j,w=data[1,d,a,b]
        R[j]+=w*(x*x-1)*Q(8+I.bit_count(),9)
        for i in BITS:
            if I&i:
                j,w=data[0,d^i,a^i,b^i]
                R[j]-=h*w*gain
    return nb.norm({j:nb.ceil(v,10**14) for j,v in R.items()if v})

def append(s,plan):
    data=H.positions(s)
    for rec in plan:
        s.ge('transmono29',price(s,data,rec))

def best(p,w,limit):
    if p<=w:return 1.,0.
    lo,hi=1.,limit
    for k in range(21):
        v=(lo+hi)*.5
        if p*(2/v-4/(v*v+1)**2)>w:lo=v
        else:hi=v
    x=hi
    return x,p*(4*x-6+4/(x*x+1))-w*(x*x-1)


def discover(groups,limit):
    for (d,a,b),choices in groups.items():
        score,X,I=max((v,x,M)for M,p,w in choices for x,v in [best(p,w,limit)])
        if score>1e-15:
            yield [d,a,b,I,round(SCALE*X)]
