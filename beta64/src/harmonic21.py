"""Positive-price projections at a fixed pair of exterior events."""
from bounds21 import *
from collections import defaultdict
def conditional(s):
 for tag,U,b in [('seven',K,6),('R',P,3),('J',G,3)]:
  for g,h in product(U,repeat=2):
   def entry(i,j,a,b):return s.k[key(tag,i,j,a,b,g,h)]
   src=[];dst={};W=[]
   for i,j in product(range(b),repeat=2):
    src.append(entry(i,j,0,0))
    row=defaultdict(F)
    for (u,p),(v,q) in product(spread(i),spread(j)):
     a0,b0=coarse(u,b),coarse(v,b)
     dst.setdefault((a0,b0),entry(a0,b0,1,1))
     row[a0,b0]+=p*q
    W.append(row)
   lab=sorted(dst);ix={k:i for i,k in enumerate(lab)}
   terms=[{ix[k]:(None,p)for k,p in row.items()}for row in W]
   yield tag,(src,[dst[k] for k in lab],terms)
def hcuts(s,rec):
 groups=list(conditional(s))
 assert len(groups)==480
 bills=[q for tag,q in groups]
 for g,c in rec:
  assert type(g)==int and 0<=g<len(groups)
  s.ge('conditional.'+groups[g][0],prices20.support(s,bills,[g,c]))
