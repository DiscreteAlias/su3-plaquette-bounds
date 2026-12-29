"""Common measured output budget across exact low inputs at one exterior."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
import corners27 as corners
import rows26
import newbase as nb

SITES=tuple(rows26.locations())

@lru_cache(None)
def block(pattern):
    assert 0<=pattern<=7
    e,h,c=[(1,2) if pattern&(1<<k) else (0,) for k in range(3)]
    sources=[(i,a,j,a) for i,a,j in product(e,h,c)]
    def coarsen(f):
        return tuple(min(3,k) for k in f)
    outputs=sorted({coarsen(f) for w in sources for f in corners.tensor(w)[0]})
    families=[]
    seen=set()
    for w in sources:
        F0=corners.tensor(w)[0]
        assert not seen.intersection(F0)
        seen.update(F0)
        A={}
        codes=[0]+([1,2] if w[0] else [])+([6,7] if w[2] else [])
        for k in codes:
            words,weights=corners.info(w,k)
            idx=tuple(outputs.index(coarsen(f)) for f in words)
            A[k]=idx,weights
        families.append(A)
    return sources,outputs,families

def row(s,rec):
    site,pattern,c,code=rec
    assert type(site)is int and 0<=site<len(SITES) and SITES[site][3]==3
    assert type(pattern)is int
    sources,outputs,families=block(pattern)
    assert len(c)==len(outputs) and all(type(k)is int and k>0 for k in c)
    assert len(code)==len(sources)
    def key(w):
        return corners.index(s,SITES[site],w)
    r=Counter()
    for f,b in zip(outputs,c,strict=True):
        r[key(f)]+=b
    for w,A,k in zip(sources,families,code,strict=True):
        assert type(k)is int and k in A
        ids,T=A[k]
        H=max(sum(v/c[j]for j,v in zip(ids,t,strict=True)) for t in T)
        assert H>0
        r[key(w)]-=nb.floor(1/H,10**10)
    return nb.norm(r)

def append(s,plan):
    for rec in plan:
        s.ge("pooled33."+str(rec[1]),row(s,rec))
