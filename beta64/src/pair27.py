"""Low-label representation maps and directed coefficient bounds."""
from fractions import Fraction as Q
from math import isqrt,prod,factorial
from collections import Counter
from itertools import product
import elementary27 as el
import sectors27 as sx
if not __debug__:raise SystemExit("Enable Python assertions")
def bounds():
    C=Counter();x=Q(16,15);Z=Counter({(0,0):1})
    for j in range(49):
        H=Counter()
        for (p,r),m in Z.items():
            C[p,r]+=m*x**j/factorial(j)
            for u,v in ((p+1,r),(p,r+1),(p-1,r),(p,r-1),(p+1,r-1),(p-1,r+1)):
                if min(u,v)>=0:H[u,v]+=m
        Z=H
    tail=(6*x)**49/factorial(49)/(1-6*x/50)
    def interval(a,D):
        if a==(0,0):return Q(1),Q(1)
        return C[a]/(D*(C[0,0]+tail)),(C[a]+tail)/(D*C[0,0])
    return [interval(i,d) for i,d in zip(((0,0),(1,0),(0,1),(2,0),(0,2),(1,1)),el.d,strict=True)]
def root(a,up=False):
    m=10**24
    return Q(isqrt((a*m*m)//1)+int(up),m)
