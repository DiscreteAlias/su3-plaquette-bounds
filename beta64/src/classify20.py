"""Exact classification of a pinned point in the other reflection families."""
from outside20 import *
from collections import defaultdict
def psd(B,n):
 assert all(B[j,i]==v for (i,j),v in list(B.items()))
 if n==513:
  assert all(not i or not j or i==j or not v for (i,j),v in B.items())
  r=B[0,0]
  for i in range(1,n):
   t0,b=B[i,i],B[i,0]
   if t0<0 or (not t0 and b):return False
   if t0:r-=b*b/t0
  return r>=0
 A=[[B[i,j] for j in range(n)]for i in range(n)]
 # rational congruence. A zero diagonal forces its whole remaining row to vanish
 for i in range(n):
  row=A[i];d=row[i]
  if d<0:return False
  if not d:
   if any(row[i+1:]):return False
   continue
  for j in range(i+1,n):
   q=row[j]/d
   if not q:continue
   for k in range(j,n):A[j][k]-=q*row[k]
 return True
def audit(s,z,spec,report=True):
 counts=Counter();bad=Counter();fail=set();neg=0
 want=defaultdict(list)
 for pos,v in spec:want[pos].append(v)
 small=Counter();worst=(F(0),)
 for pos,(tag,n,M) in enumerate(gram.tests(s.k)):
  counts[tag]+=1
  B=defaultdict(F)
  for (i,j,k),w in M.items():B[i,j]+=F(w)*z[k]
  ok=psd(B,n)
  if not ok:fail.add(pos);bad[tag]+=1
  for v in want.pop(pos,[]):
   assert not ok and len(v)==n and all(type(i)==int for i in v)
   assert sum(a*v[i]*v[j]for (i,j),a in B.items())<0
   neg+=1
  if ok:continue
  for i,j in combinations(range(n),2):
   x,y,h=B[i,i],B[i,j],B[j,j]
   if y and y*y>x*h:
    small[tag]+=1
    if x*h:worst=max(worst,(y*y/(x*h),tag,pos,i,j,float(x/z[s.one]),float(y/z[s.one]),float(h/z[s.one])))
 assert not want and neg==len(spec)
 assert set(p for p,v in spec)==fail
 if report:
  print('classifications',sum(counts.values()),len(fail),neg,bad,flush=True)
  print('negative 2x2 minors',sum(small.values()),small,'worst',float(worst[0]),worst[1:])
 return counts,bad,neg
