"""A six-face residual bound using only stored linear rows and nonnegativity."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm

C=range(4)
BAR=(0,2,1,3)
def canon(*pairs):
    return min(tuple(sorted(tuple(sorted((m[a],m[b]))) for a,b in pairs)) for m in (C,BAR))

def primitive(r):
    den=lcm(*(q.denominator for q in r.values()))
    nums={j:int(v*den) for j,v in r.items() if v}
    g=gcd(*nums.values()) or 1
    return tuple(sorted((j,w//g) for j,w in nums.items()))

def square_groups(k,e,t):
    """Equivalence classes of four-term square masses, certified by actual equations."""
    pre={col:key[:4] for key,col in k.items() if col in t}
    assert len(t)==len(pre)==2888 and len(set(pre.values()))==722
    parent={p:p for p in pre.values()}
    def find(j):
        while j!=parent[j]:
            parent[j]=parent[parent[j]]
            j=parent[j]
        return j
    for r in e:
        if len(r)!=8 or not all(i in t for i in r) or set(r.values())!={1,-1}: continue
        left={pre[i] for i,v in r.items() if v==1}
        right={pre[i] for i,v in r.items() if v==-1}
        if len(left)==len(right)==1:
            parent[find(left.pop())]=find(right.pop())
    groups={j:find(pre[j]) for j in t}
    assert len(set(groups.values()))==226
    return groups

def face_debit(d,res):
    """Return rational loss replacing ALL faces and old.one, in units of res.
    res[j] = b*T[j] + dual_sum[j] - D*[j=y]. Charge all other columns separately.
    """
    k,e,a,c,t,n=d
    one=k['old','one']
    assert {one:1,**{j:-v for j,v in t.items()}} in e
    cell={key[1]:j for key,j in k.items() if key[0]=='faces'}
    assert len(cell)==126
    equal=lambda s:any(x==y for x,y in s)
    cuts={primitive(r) for r,kind in zip(a,n) if kind=='slice'}
    # Multiplicity in ordered six-face configurations in which the first
    # or second pair is equal. Their total mass is at most one.
    mult=Counter()
    reduced=Counter()
    cells=set(cell.values())
    all_eq={primitive(r) for r in e if not cells.isdisjoint(r)}
    bins=((0,),(1,),(2,),(3,4,5,6))
    bar=(0,2,1,4,3,5,6)
    for first,second in product(list(product(C,C)),repeat=2):
        plane=canon(first,second)
        if not equal(plane):continue
        f=Counter(cell[canon(*plane,(u,v))] for u,v in product(C,C))
        mult.update(f)
        mu=Counter()
        for x,y,z,w,q in product(*(bins[m] for pair in plane for m in pair),C):
            key=min((g[x],g[y],*sorted((g[z],g[w])),q)for g in (range(7),bar))
            mu[k[key]]+=1
        f.subtract(mu)
        assert primitive(f) in all_eq
        reduced.update(mu)
    assert set(mult)=={j for s,j in cell.items() if equal(s)}
    groups=square_groups(k,e,t)
    # t-reduced is nonnegative after applying recorded equalities for sums
    # over the four vacancy counts, hence mult.x = reduced.x <= t.x = 1.
    gap=Counter()
    assert all(groups[k[p+(q,)]]==groups[k[p+(0,)]] and
               t[k[p+(q,)]]-reduced[k[p+(q,)]]==t[k[p+(0,)]]-reduced[k[p+(0,)]]
               for p in {key[:4] for key,j in k.items() if j in t} for q in C)
    for j,v in t.items():gap[groups[j]]+=v-reduced[j]
    assert min(gap.values())>=0
    cost=Q(res[one])
    coeff=Counter()
    for s,col in cell.items():
        r=res[col]
        if equal(s):
            coeff[col]+=r
            continue
        if not r:continue
        # x=(1+T)/2, so r*x = r/2 + r*T/2. Use one of the stored
        # inequalities diag1 + 2 q T + q^2 diag2 >= 0 with q*r<0.
        cost+=Q(r,2)
        for p,(i,j) in sorted(enumerate(s),key=lambda pair: pair[1][0]==0):
            rest=s[:p]+s[p+1:]
            u=cell[canon(*rest,(i,i))]
            v=cell[canon(*rest,(j,j))]
            scale=3 if not i else 1
            q=-scale if r>0 else scale
            row=Counter({one:-2*q,col:4*q})
            row[u]+=1
            row[v]+=q*q
            if primitive(row) in cuts:break
        else:raise AssertionError(s)
        coeff[u]+=Q(abs(r),4*scale)
        coeff[v]+=Q(scale*abs(r),4)
    return cost+max([Q(0)]+[Q(v,mult[i]) for i,v in coeff.items()])
