"""Four-edge transfer tests, positive form at equal interior legs."""
from crossings import SEXTET, OCTET, ANTI, SINGLET
from combo26 import *
from newbase import lam,L
from fractions import Fraction as Q
from functools import lru_cache
from math import prod
from itertools import product
PAIR=[(1,),(2,3),(0,5)]
DIM=[1,3,3,6,6,8]
C3=[0,4,4,10,10,9]
def vr(i,j):
 if i==0:return (C3[j],)
 if j==0:return (C3[i],)
 if i==j:return (0,9)
 return (4,10)
def slope(i,a):
 return {(0,1):Q(0),(1,2):Q(-1),(1,3):Q(1),(2,0):Q(-2,3),(2,5):Q(2,3)}[i,a]
def norm2(w,u,r):
 p=Q(1)
 for i in range(4):
  a,b=w[i-1],w[i];A,B=u[i-1],u[i]
  h=Q(DIM[A]*DIM[B],3*DIM[a]*DIM[b])+slope(a,A)*slope(b,B)*Q(C3[a]+C3[b]-r[i],12)
  assert h>=0
  p*=h*Q(DIM[b],DIM[B])
 return p
@lru_cache(None)
def tensor(w):
 W=list(product(*(PAIR[i] for i in w)))
 R=list(product(*(vr(w[i-1],w[i]) for i in range(4))))
 N=[[norm2(w,u,r)for u in W]for r in R]
 if 0 in w:assert all(sum(row)==1 for row in N)
 assert max(map(sum,N))<=9
 return W,N
def supports(i):
 yield (-1,Q(1),3*t[0]**2)
 if i==1:
  yield (3,Q(0),SEXTET)
  yield (2,Q('.06'),ANTI)
 if i==2:
  yield (5,Q(0),OCTET)
  yield (0,Q('.05'),SINGLET)
@lru_cache(None)
def info(w,which):
 assert len(w)==4 and all(type(j)is int and 0<=j<=2 for j in w)
 assert type(which)is int and which in (0,1,2,5,6,7)
 W,N=tensor(w);j=which//5;k=which%5
 assert j in [0,1]
 i=j*2
 A,b,a=list(supports(w[i]))[k]
 K=[ell for ell,u in enumerate(W)if b or A==u[i]]
 def ratio(u):
  return (t[1]*(b+int(u[i]==A))/a)**2*prod(lam(L[x])[1]/lam(L[y])[0]for x,y in zip(w,u))
 k2=[ceil(ratio(W[ell]),10**17) for ell in K]
 return [W[ell]for ell in K],[[v*row[ell]for v,ell in zip(k2,K)]for row in N]
@lru_cache(None)
def factors(w,which):
 U,T=info(w,which)
 return [tuple(float(v)for v in row)for row in T]
def index(s,kt,w):
 tag,g,h,n=kt
 e,a,c,b=(min(n,x)for x in w)
 return s.k[key(tag,e,c,a,b,g,h)]
def gain(s,kt,w,which,price):
 assert w[1]==w[3]
 W,M=info(w,which)
 assert all(type(v)is int and v>0 for v in price) and len(price)==len(W)
 # Scale to reduce denominators.
 H=max(sum(k/z for k,z in zip(row,price))for row in M)
 z=Counter({index(s,kt,w):-1})
 for u,v in zip(W,price):z[index(s,kt,u)]+=ceil(v*H,10**12)
 return norm(z)
def attach(s,plan):
 l=list(locations());ini=len(s.rows);seen=set()
 for j,w,which,q in plan:
  assert type(j)is int and 0<=j<len(l)
  w=tuple(w);kt=l[j]
  row=gain(s,kt,w,which,q)
  k=tuple(sorted(row.items()))
  if k not in seen:
   seen.add(k);s.ge('four27.'+kt[0]+'.'+str(which%5),row)
 print('four-edge',ini,len(s.rows),Counter(s.tags[ini:]),flush=True)
