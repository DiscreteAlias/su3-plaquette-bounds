"""Directed enclosures of the true, unrounded allocation weights."""
from prices20 import *
from collections import defaultdict
@lru_cache(None)
def weights(h,i,j):
 def one(i,J):
  d=F(dim(*J),3*dim(*L[i]))
  return d*lam(L[i])[0]/lam(J)[1],d*lam(L[i])[1]/lam(J)[0]
 tree=defaultdict(lambda:[F(0),F(0)])
 for I,J in product(step(L[i],False),step(L[j],False)):
  for a in (0,1):tree[coarse(I,h),coarse(J,h)][a]+=one(i,I)[a]*one(j,J)[a]
 return {p:(floor(lo,10**22),ceil(hi,10**22))for p,(lo,hi) in tree.items()}
