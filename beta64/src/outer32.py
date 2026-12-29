"""One tensor with four corner labels. Exact dual prices for all its arm marginals."""
from corner32 import *
from itertools import combinations
from functools import lru_cache
import numpy as np
DSET=(0,1,3,5,7,15)
@lru_cache(None)
def maps():
 return np.array([[[16*k+4*((a>>k&1)+2*(b>>k&1))+(h>>k&1)+2*(h>>((k-1)%4)&1)for k in range(4)]for h in range(16)]for a,b in product(range(16),repeat=2)])
def far(s,f,d):
 J=[Counter()for _ in range(64)]
 for h,i in enumerate(bits):
    for (t,v),R in sets(s,f,d,i).items():
        J[16*h+4*t+v[0]+2*v[2]].update(R)
 return J
@lru_cache(None)
def directions():
 y=[]
 for j in range(16):
    for h in range(j):
        v=np.zeros(16,dtype=int);v[j]=1;v[h]=-1
        y.append(np.outer(v,v).ravel())
 for i in range(1,16):
    v=np.array([1-2*((i&j).bit_count()%2)for j in range(16)])
    y.append(np.outer(v,v).ravel())
 return np.array(y)
def row(s,D,rec):
 f,d,c,groups=rec
 assert f in range(3)and d in DSET and len(c)==64 and all(type(x)is int and abs(x)<=10**12 for x in c)
 L=np.array(c,dtype=np.int64)[maps()].sum(axis=2)
 assert len(groups)<=16000
 for k,h,m in groups:
    assert 0<=k<len(directions()) and 0<=h<16 and type(m)is int and 0<=m<=10**12
    L[:,h]+=m*directions()[k]
 P=Counter()
 for j,(a,b) in enumerate(product(range(16),repeat=2)):
    k,w=D[f,d,a,b];P[k]+=int(max(L[j]))*w
 for price,J in zip(c,far(s,f,d)):
    for k,t in J.items():P[k]-=price*t
 return nb.norm(P)
def append(s,plan):
 D=p.patch.positions(s)
 for rec in plan:
    r=row(s,D,rec)
    assert r
    s.ge('outer32.'+str(rec[0]),r)
