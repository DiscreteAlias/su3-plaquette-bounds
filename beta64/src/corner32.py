"""Necessary corner marginal identities from the four-path tensor."""
from live31 import *
from graph19 import read
from itertools import product
from check_path31 import Quick
C=((0,),(1,2),(3,))
B=((0,),(1,2,3))
def sets(s,f,d,i):
 g=pr.near(i,d)
 m=defaultdict(Counter)
 for w,h,a,b,u in product(C[f],B[int(bool(d&i))],range(4),range(4),pr.rr.P):
    j=s.k[pr.rr.key('R',w,h,a,b,g,u)]
    m[int(a>0)+2*int(b>0),u][j]+=1
 return m
def diag(s,f,d):
 m={i:sets(s,f,d,i)for i in bits}
 for i in bits:
    j=bits[(bits.index(i)+1)%4]
    row=Counter()
    for h,u in product(range(4),pr.rr.P):
        if u[0]:row.update(m[i][h,u])
        if u[2]:row.subtract(m[j][h,u])
    R=nb.norm(row)
    if R:yield i,R
def append(s,plan):
 for f,d,i in plan:
    assert f in range(3) and d in range(16) and i in bits
    R=dict(diag(s,f,d))[i]
    s.ge('corner32.plus',R);s.ge('corner32.minus',{k:-v for k,v in R.items()})
