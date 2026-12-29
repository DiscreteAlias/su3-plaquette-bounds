"""Adverse linear row checks after restoring resolved finite charges.
The only identities involving affected columns are the two sums of conditional charges.
"""
import pair19 as p
from fractions import Fraction as F
from collections import Counter
from itertools import product
def exact(s,z,label):
 m=z[s.one];scale=10**50
 def cost(v):
  if sum(v)<=1:return (F(sum(v)),)*2
  a=sum(p.C[u] for u in p.shifts(*v))
  lo=(a/(6*(p.C[v]+p.tail))-p.t[1])/p.delta[1]
  hi=((a+6*p.tail)/(6*p.C[v])-p.t[0])/p.delta[0]
  return p.floor(lo,scale),p.ceil(hi,scale)
 G=list(map(cost,p.R))
 assert all(G[i]==G[p.dual[i]] and p.G[i][0]<=u<=v<=p.G[i][1] for i,(u,v) in enumerate(G))
 def num(d):return sum(z[j]*v for j,v in d.items())
 def measured(i):return num(s.parts[0,0][0][i])
 def bounded(q,terms):return tuple(q+sum(w[n]*a for w,a in zip(G,terms))for n in (0,1))
 y=bounded(z[s.k['gTail',]],list(map(measured,range(15))))
 changed={s.y:y}
 eq=[]
 for r in (0,1):
  a=Counter({s.y:1});T=[0,0];tail=0
  for j in range(16):
   h=min(j,p.dual[j]);k=s.k['charge',r,h];a[k]-=1
   q=z[s.k['gTail',r,h]];tail+=q
   vals=[num(s.fine[r][i,j])for i in range(16)]
   assert sum(vals)==measured(j)
   assert all(vals[i]==num(s.fine[r][j,i])==num(s.fine[r][p.dual[i],p.dual[j]])for i in range(16))
   x=bounded(q,vals[:15])
   assert changed.setdefault(k,x)==x
   for i in range(2):T[i]+=x[i]
  eq.append(dict(a))
  assert tail==z[s.k['gTail',]] and tuple(T)==y
 assert len(changed)==21
 assert [r for r in s.eq if not changed.keys().isdisjoint(r)]==eq
 assert all(0<=a<=b<=m*s.limits[k]for k,(a,b) in changed.items())
 rows=0
 for t0,r in zip(s.tags,s.rows):
  if changed.keys().isdisjoint(r):continue
  rows+=1
  lo=sum(c*(changed[j][int(c<0)] if j in changed else z[j])for j,c in r.items())
  assert lo>=0,(t0,lo)
 print('RESTORED',label,rows,'inequalities and two sums PASS, y in',*[str((t*10**22)//m+i)for i,t in enumerate(y)],'units of 1e-22')
 return y[1]/m
