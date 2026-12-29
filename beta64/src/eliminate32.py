"""Real cross terms are free. Eliminate them by a nonnegative row combination."""
from collections import Counter
from fractions import Fraction as Q
from graph19 import read
import newbase as nb
N=41924
def reduce(s,plan):
 R=Counter()
 weights=Counter()
 for i,b in plan:
    assert type(i)is type(b)is int and 0<=i<len(s.rows)and b>0
    r=s.rows[i];m=max(map(abs,r.values()))
    weights[i]+=b
    for j,v in r.items():R[j]+=-((-b*v*10**18)//m)
 # Pay any upward rounding on signed transfer columns out of old word caps.
 for i,(tag,r)in enumerate(zip(s.tags,s.rows)):
    if tag!='live31.word':continue
    a=max([0]+[-((-R[j])//(-v))for j,v in r.items()if j>=N and v<0])
    if a:
        for j,v in r.items():R[j]+=a*v
 assert all(v<=0 or j<N for j,v in R.items())
 return nb.norm({j:v for j,v in R.items()if j<N})
def append(s,records):
 for plan in records:
    r=reduce(s,plan);assert r
    s.ge('eliminate32',r)
