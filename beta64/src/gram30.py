from newbase import norm
from rows26 import key,G,P,K
from itertools import product
from collections import Counter
def columns(s,a,b,kind):
    n=7 if kind=='seven' else 4
    assert kind in ('seven','R','J') and 0<=a<=b<n
    U=list(product(range(n),dict(seven=K,R=P,J=G)[kind]))
    return [[s.k[key(kind,i,j,a,b,g,h)] for j,h in U] for i,g in U]
def row(s,rec,cache=None):
    k,a,b,V=rec
    if cache is None:cache={}
    if (k,a,b)not in cache:cache[k,a,b]=columns(s,a,b,k)
    M=cache[k,a,b]
    assert len(M)==len(V) and all(type(q)is int for q in V)
    R=Counter()
    for x,r in zip(V,M):
        if x:
            for j,y in zip(r,V):R[j]+=x*y
    return norm(R)
def append(s,plan):
    cache={}
    for p in plan:s.ge('farGram30.'+p[0],row(s,p,cache))
