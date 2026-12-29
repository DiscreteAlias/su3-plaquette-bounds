"""Combine rotation and retained branches at one mark before charging each destination."""
from rows26 import *
DEN=10**8
SCALE=10**9
def directions(i,j,n):
 yield None
 for side,v in enumerate([i,j]):
  for k,(source,B,b,a) in enumerate(LOW):
   if source==v:yield side,min(B,n),F(b),F(a)
def aggregate(s,kt,plan):
 tag,g,h,n=kt
 costs,prices=plan
 assert len(costs)==(n+1)**2 and min(costs)>0 and all(type(c)is int for c in costs)
 R=Counter()
 for (a,b),c in zip(product(range(n+1),repeat=2),costs):
  R[s.k[key(tag,a,b,1,1,g,h)]]+=c
 assert len(prices)==n*n
 for (i,j),rec in zip(product(range(n),repeat=2),prices):
  if rec is None:continue
  z,c,T0=rec
  assert all(type(a)is int for a in (z,c,*T0)) and z>0 and min(T0)>=0
  z=F(z,DEN);c=F(c,DEN)
  p,E=event(s,kt,1,i,j)
  # L = (theta-z)P + 2 c p_0 - sum (c^2/(z+g_b))p_b
  L=T0[0]
  V=[L]*len(E)
  R[p]+=2*L*(z-3*t[0]**2)
  for b,indices in enumerate(groupsum(s,kt,i,j)):
   k=2*L*(c*c/(z+gaps[b])-2*c*int(b==0))
   for u in indices:R[u]+=k
  for amount,rec in zip(T0[1:],list(directions(i,j,n))[1:],strict=True):
   if not amount:continue
   side,B,b,a=rec
   R[p]-=2*amount*a
   for u,e in enumerate(E):V[u]+=amount*(b+int(e[side]==B))
  for t0,(a,b,v,w) in zip(V,E):
   if t0:R[p]+=w*t0*t0/costs[(n+1)*a+b]
 return norm({i:ceil(v,10**5)for i,v in R.items()})
def more26(s,tag='e26'):
 start=len(s.rows)
 add26(s,tag)
 sites=list(locations());seen=set()
 for k,c in read('mix'+tag):
  assert type(k)is int and 0<=k<len(sites)
  r=aggregate(s,sites[k],c)
  t0=tuple(sorted(r.items()))
  if t0 not in seen:s.ge('pooled26.'+sites[k][0],r);seen.add(t0)
 print('Pooled',tag,start,len(s.rows),Counter(s.tags[start:]),flush=True)
