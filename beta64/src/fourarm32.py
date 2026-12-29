"""Project the four-wing tensor onto a weighted fundamental insertion."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import patch28 as wing
import rotate29 as rot
import newbase as nb
K=10**5
H=18*rot.T**6
G=rot.G2/(3*rot.T**2)
F=(Q(0),Q(1),2+G)
def coeff(data,rec):
    d,v,p=rec
    assert type(d)is type(v)is int and 0<=d<16 and d%2==0 and v>0
    assert len(p)==8 and all(type(y)is int and y>=0 for y in p)and max(p)>0
    x=[Q(y,K)for y in p]
    u=Q(v,K)
    R=Counter()
    for a,b in product(range(16),repeat=2):
        k,c=data[0,d,a,b]
        i=int(a&1);j=int(b&1)
        w=x[a//2]*(1-i);z=x[b//2]*(1-j)
        R[k]+=H*c*(G*(Q(1)/(F[i+j]+u)-w-z+(u*w*z))-w*z)
        if not(i|j):
            k,c=data[1,d|1,a|1,b|1]
            R[k]+=w*z*c
    return R
def row(data,rec):
    R=coeff(data,rec)
    return nb.norm({k:nb.ceil(v,10**18)for k,v in R.items()if v})
def append(s,plan):
    data=wing.positions(s)
    for rec in plan:
        r=row(data,rec)
        assert r
        s.ge('fourarm32.'+str(rec[0]),r)
