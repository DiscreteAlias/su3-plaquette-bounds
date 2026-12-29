"""Weighted x-reflection costs for swaps of two coupled paths. Rows >=0."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
import patch28 as wing
import newbase as nb
import adjacent30 as adj
if not __debug__:raise SystemExit('Assertions required')
BITS=(1,2,4,8)
UNIT=10**6
GRID=10**18
H=adj.COST[3]+adj.COST[5]
O=nb.floor(6*nb.lam((2,0))[0]**3+8*nb.lam((1,1))[0]**3,10**20)
COST={1:(adj.COST[1],0),2:(H,O)}
def row(data,rec):
    mode,i,j,d,Y=rec
    assert all(type(b)is int for b in (mode,i,j,d))
    assert mode in COST and i in BITS and j in BITS and 0<=d<=15 and not d&(i|j)
    assert len(Y)>0
    seen=set();R=Counter()
    def add(f,u,a,b,p):
        k,z=data[f,d|u,a|u,b|u];R[k]+=p*z
    for a,x,V in Y:
        assert type(a)is int and 0<=a<=15 and not a&(i|j) and a not in seen
        seen.add(a)
        assert type(x)is int and x>0
    for l,(a,x,V) in enumerate(Y):
        assert len(V)==l+1
        for (b,y,_),t in zip(Y,V):
            assert type(t)is int and t>0
            g=Q(t,UNIT)
            c=Q(x*y*(1+(a!=b)),UNIT**2)
            add(mode,i,a,b,c*g/2)
            add(mode,j,a,b,c/(2*g))
            for f,p in enumerate(COST[mode]):
                if p:add(f,0,a,b,-c*p)
    return nb.norm({k:nb.ceil(v,GRID)for k,v in R.items()if v})

def append(s,plan):
    data=wing.positions(s)
    for rec in plan:
        R=row(data,rec)
        assert R
        f,i,j,d,_=rec
        shape='diag' if i==j else ('straight' if max(i,j)==4*min(i,j) else 'bent')
        s.ge('crossgeo31.'+shape+'.'+str(f),R)
    return len(plan)
