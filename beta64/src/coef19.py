"""Finite character coefficients and majorants for SU(3) at β=32/5."""
from fractions import Fraction as F
from collections import Counter
from math import factorial
from functools import lru_cache
from itertools import product
B=F(32,5)
def dim(a,b):return (a+1)*(b+1)*(a+b+2)//2
def shifts(a,b):
 for c,d in [(a+1,b),(a-1,b+1),(a,b-1),(a,b+1),(a+1,b-1),(a-1,b)]:
  if c>=0 and d>=0:yield c,d
@lru_cache(None)
def sums(beta=B,n=60):
 x=Counter({(0,0):1})
 q=beta/6
 total=Counter()
 d=6**0
 for j in range(n+1):
  assert sum(dim(*v)*h for v,h in x.items())==d
  nxt=Counter()
  wt=q.numerator**j*q.denominator**(n-j)*(factorial(n)//factorial(j))
  for (a,b),c in x.items():
   total[a,b]+=c*wt
   for v in shifts(a,b):nxt[v]+=c
  x=nxt;d*=6
 scale=q.denominator**n*factorial(n)
 tail=scale*beta**(n+1)/factorial(n+1)/(1-beta/(n+2))
 return total,tail,scale
def parameters(beta=B):
 C,e,s=sums(beta)
 z=C[0,0]
 def ratio(n,d=1):return F(n,d)/(z+e),(F(n,d)+e)/z
 t=ratio(C[1,0],3)
 a=ratio(C[2,0]+C[1,0]+C[1,1]+z,18)
 tp=a[0]-t[1]**2,a[1]-t[0]**2
 y=72*t[0]**6,72*t[1]**6
 u=t[0]+72*t[0]**5*tp[0],t[1]+72*t[1]**5*tp[1]
 return (F(z,s),(z+e)/s),t,tp,y,u
