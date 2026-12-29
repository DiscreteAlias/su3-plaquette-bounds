"""Check the new corner and pooled-output prices by direct enumeration."""
from collections import Counter
from math import gcd
from itertools import product
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from graph19 import ext, read
import rows26
import corners27 as cc
import newbase as nb

def measure(s):
    D = {}
    for key,col in s.k.items():
        if key[0] != 'wing':continue
        _,f,word=key
        orbit=ext.wings(word)
        assert 16%len(orbit)==0
        for elem in orbit:
            def bitmask(t):return sum(2**j*elem[j][t] for j in range(4))
            D[f,bitmask(0),bitmask(1),bitmask(2)] = col, 16//len(orbit)
    assert len(D)==12288
    return D


def separate(s, D, rec):
    f,d=rec[:2]
    k=rec[2] if len(rec)==5 else None
    c,grams=rec[-2:]
    assert max(map(abs,c))<=10**13
    prices=np.array(c,dtype=np.int64).reshape(-1,4,2,2)
    cap=np.full((16,16),-10**17,dtype=np.int64)
    masks=np.arange(16)
    for h,V in enumerate(grams):
        U=np.array(V,dtype=np.int64).reshape(-1,16)
        assert U.shape[0]<=16 and np.max(np.abs(U),initial=0)<=10**7
        b=U.T@U
        for j in range(4):
            lo=h>>j&1
            hi=h>>((j+3)%4)&1
            t=(masks>>j)&1
            b+=prices[4 if j==k and h>=16 else j,t[:,None]+2*t[None,:],hi,lo]
        cap=np.maximum(cap,b)
    out=Counter()
    for a,b in product(range(16),repeat=2):
        i,w=D[f,d,a,b]
        out[i]+=w*int(cap[a,b])
    for j in range(4):
        near=tuple(d>>((j+t)%4)&1 for t in [1,2,3])
        for l,m,a,b,u,v,w in product(((0,),(1,2),(3,))[f], ((0,),(1,2,3))[d>>j&1],range(4),range(4),range(2),range(2),range(2)):
            i=s.k[rows26.key('R',l,m,a,b,near,(u,v,w))]
            out[i]-=16*int(prices[4 if j==k and v else j,int(a!=0)+2*int(b!=0),w,u])
    g=gcd(*out.values())
    return {i:w//g for i,w in out.items() if w}


sites=list(rows26.locations())
@lru_cache(None)
def words(w):
 return list(product(*[(1,) if a==0 else ((2,3) if a==1 else (0,5)) for a in w]))
def budget(w,c,k):
 F,T=cc.info(w,k)
 assert set(F)<=set(words(w))
 p=[c[tuple(min(u,3)for u in f)] for f in F]
 return max(sum((d/v for d,v in zip(row,p,strict=True)),Q(0))for row in T)
def parse(s,rec,mat):
 if mat:
  a,m,d,b,tests=rec
  sources=[(i,j)for i,j in product(range(3),repeat=2) if bool(i)+2*bool(j)==m]
  W=[(i,u,j,v)for i,j in sources for u,v in product(range(3-d,3),repeat=2)]
  weights={}
  for (i,j),(k,G) in zip(sources,tests,strict=True):
   for u,v in product(range(3-d,3),repeat=2):
    X=sum(Q(g[u-3+d],10**9)*Q(g[v-3+d],10**9)for g in G)
    weights[i,u,j,v]=(k,X)
 else:
  a,m,b,tests=rec
  W=[(i,u,j,u)for i,u,j in product(range(3),repeat=3)if bool(i)+2*bool(u)+4*bool(j)==m]
  weights=dict(zip(W,tests,strict=True))
 tag,g,h,n=sites[a]
 assert n==3 and tag in ('R','J')
 C=Counter(f for w in W for f in words(w))
 assert set(C.values())=={1}
 out=sorted(set(tuple(min(t,3)for t in f)for f in C))
 c={f:Q(u,10**9 if mat else 1) for f,u in zip(out,b,strict=True)}
 def key(w):
  i,u,j,v=w
  return s.k[rows26.key(tag,i,j,u,v,g,h)]
 r=Counter()
 for f,b in c.items():r[key(f)]+=b
 for w in W:
  if mat:
   k,X=weights[w]
   H=budget(w,c,k)
   D=X*(2-H*X)
   q=10**15
  else:
   D=1/budget(w,c,weights[w])
   q=10**10
  assert type(D)is Q
  r[key(w)]-=Q((D.numerator*q)//D.denominator,q)
 return nb.norm(r)

def crosscheck(s):
    # Directly enumerate R events and the measured wing orbits, then
    # reconstruct pooled budgets without using the production block layout.
    D = measure(s)
    tested = 0
    for key, start in (("adaptive33", 141976), ("joint33", 151386)):
        for family, records in read(key):
            for rec in records:
                if family in ("corner33", "forward33"):
                    assert s.rows[start] == separate(s, D, rec)
                    tested += 1
                if family in ("pooled33", "matrix33"):
                    assert s.rows[start] == parse(s, rec, family=="matrix33")
                    tested += 1
                start += 1
    assert tested == 111 + 2319
    print("Independent coefficient checks PASS", tested)
