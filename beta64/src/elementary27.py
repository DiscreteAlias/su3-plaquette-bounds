"""Low-label representation maps and directed coefficient bounds."""
from collections import Counter
from itertools import product
from fractions import Fraction as Q
from math import prod,factorial
from pathlib import Path
import gzip,json,sys
if not __debug__:raise SystemExit('Run with assertions on')
root=Path(__file__).resolve().parent
d=(1,3,3,6,6,8)
images=((1,),(2,3),(0,5))
def projector(x,y,k,l,i,j):
    """Entry ((k,i),(l,j)) of the projection onto y in 3 tensor x."""
    e=int(k==l and i==j)
    if x==0:return e
    if x==1:return Q(e+(1 if y==3 else -1)*(k==j and l==i),2)
    z=Q(int(k==i and l==j),3)
    return z if y==0 else e-z
def corner(x,y,A,B):
    indices=list(product(range(d[x]),range(d[y])))
    mx={}
    for i,j in indices:
        for m,n in indices:
            mx[i,j,m,n]=sum(projector(x,A,k,l,i,m)*projector(y,B,k,l,j,n)
                for k,l in product(range(3),repeat=2))
    if not x or not y:
        fir=mx[0,0,0,0]
        assert all(v==fir*(i==m and j==n) for (i,j,m,n),v in mx.items())
        return (fir,)
    # Resolve trace vs traceless for equal labels, symmetric vs alternating for opposite labels.
    base=mx[0,1,0,1]
    if x==y:
        off=mx[0,0,1,1]
        assert all(v==base*(i==m and j==n)+off*(i==j and m==n)for(i,j,m,n),v in mx.items())
        return (base+3*off,base)
    off=mx[0,1,1,0]
    assert all(v==base*(i==m and j==n)+off*(i==n and j==m)for(i,j,m,n),v in mx.items())
    return (base-off,base+off)
data={(x,y,A,B):corner(x,y,A,B)for x,y in product(range(3),repeat=2)for A,B in product(images[x],images[y])}
def norms(w):
    f=list(product(*(images[i] for i in w)))
    ans=[]
    for v in product(*[range(2 if w[i-1]*w[i] else 1) for i in range(4)]):
        ans.append([prod(Q(d[w[i]],d[u[i]])*data[w[i-1],w[i],u[i-1],u[i]][v[i]] for i in range(4)) for u in f])
    return f,ans
def enclosures():
    # Walk through degree 48 with one global geometric tail.
    q=Q(16,15); Z=Counter({(0,0):1});beta=6*q;C=Counter()
    for j in range(49):
        H=Counter()
        for (p,r),n in Z.items():
            C[p,r]+=n*q**j/factorial(j)
            for i,k in ((p+1,r),(p,r+1),(p-1,r),(p,r-1),(p+1,r-1),(p-1,r+1)):
                if min(i,k)>=0:H[i,k]+=n
        Z=H
    rem=beta**49/factorial(49)/(1-beta/50)
    return (C[1,0]+rem)/(3*C[0,0]), C[1,1]/(8*(C[0,0]+rem))
