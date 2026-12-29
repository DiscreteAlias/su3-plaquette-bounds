"""Pool all diagonal and mixed occupied words over one measured output budget."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
import corners27 as corners
import rows26
import newbase as nb

SITES=tuple(rows26.locations())
GRID=10**9

@lru_cache(None)
def block(pattern,legs):
    assert 0<=pattern<=3 and legs in (2,3)
    e,c=[(1,2) if pattern&(1<<k) else (0,) for k in range(2)]
    marks=list(product(e,c))
    arms=tuple(range(3-legs,3))
    sources=[(i,a,j,b)for i,j in marks for a,b in product(arms,repeat=2)]
    def bin(f):
        return tuple(min(3,k)for k in f)
    outputs=sorted({bin(f) for w in sources for f in corners.tensor(w)[0]})
    families=[];seen=set()
    for w in sources:
        F0=corners.tensor(w)[0]
        assert not seen.intersection(F0)
        seen.update(F0)
        A={}
        for k in [0]+([1,2] if w[0] else [])+([6,7] if w[2] else []):
            words,weights=corners.info(w,k)
            idx=tuple(outputs.index(bin(f)) for f in words)
            A[k]=idx,weights
        families.append(A)
    return marks,arms,sources,outputs,families

def row(s,rec):
    site,pattern,legs,prices,tests=rec
    assert type(site)is int and 0<=site<len(SITES) and SITES[site][3]==3
    assert type(pattern)is type(legs)is int
    marks,arms,sources,outputs,families=block(pattern,legs)
    assert len(prices)==len(outputs) and all(type(k)is int and k>0 for k in prices)
    assert len(tests)==len(marks)
    def key(w):
        return corners.index(s,SITES[site],w)
    r=Counter()
    for f,b in zip(outputs,prices,strict=True):
        r[key(f)]+=F(b,GRID)
    for t,(k,gram)in enumerate(tests):
        assert len(gram)==legs and all(len(g)==legs and all(type(j)is int for j in g)for g in gram)
        for a,b in product(range(legs),repeat=2):
            i=t*legs*legs+a*legs+b
            w=sources[i]
            A=families[i]
            assert type(k)is int and k in A
            v=F(sum(g[a]*g[b] for g in gram),GRID**2)
            ids,T=A[k]
            H=GRID*max(sum(x/prices[j]for j,x in zip(ids,row,strict=True)) for row in T)
            assert H>0
            r[key(w)]-=nb.floor(2*v-v*v*H,10**15)
    return nb.norm(r)

def append(s,plan):
    for rec in plan:
        s.ge("matrix33."+str(rec[1]),row(s,rec))
