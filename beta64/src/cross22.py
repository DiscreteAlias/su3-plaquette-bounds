from mixed22 import *
from itertools import combinations
def gap(s,z,grp,i,j,h):
 label,b,src,dst,wt=grp
 D=10**22
 u=v=0
 for a in (i,j):
  for c in (i,j):
   r=b*a+c;p=z[src[r]]
   fac=(1 if a==i else h)*(1 if c==i else h)
   u+=fac*3*t[0]**2*p*D
   for Q,(_,W) in wt[r].items():v+=fac*(1+isqrt((p*z[dst[Q]]*W.numerator*D**2)//W.denominator))
 return F(u,v)
