from newbase import *
import numpy as np
from time import time
def add(s,records):
 for tag,k,h in records:
  if tag=='alloc':
   j,a=s.cones[k]
   assert len(h)==len(a) and min(h)>0
   s.ge('alloc2',mix((-floor(9*t[0]**4),vv(j)),*[(ceil(v*sum(h)/r),vv(y))for (y,v),r in zip(a,h)]))
  elif tag=='leg':
   row=s.families[tuple(k)]
   assert len(h)==len(row)
   s.ge('legmat',mix(*[(h[i]*h[j],vv(v)) for i,u in enumerate(row)for j,v in enumerate(u)]))
  else:raise ValueError(tag)
