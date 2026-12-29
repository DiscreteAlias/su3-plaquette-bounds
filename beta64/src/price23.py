"""Integer multiple-output support rows. The selector and prices are untrusted."""
from bundle22 import *
def groupPrice(grp,items):
 code,rhs,entries=grp
 weights0,prices=items
 assert len(rhs)==len(weights0) and len(prices)==len(entries)
 row=Counter()
 def charge(v):
  assert type(v)is int and v>0
  return F(v,10**11)
 b=F(0)
 for (p,w),v in zip(rhs,weights0):
  c=charge(v)
  row[p]+=c
  b+=w[1]/c
 for (p,others),bill in zip(entries,prices):
  if bill==[]:continue
  assert len(bill)==len(others)
  m=b
  for (q,w),v in zip(others,bill):
   c=charge(v);row[q]+=c
   m+=w[1]/c
  row[p]-=floor(9*t[0]**4/m,10**13)
 return norm(row)
def impose(s,rec):
 U=list(bundles(s));assert len(U)==768
 for k,items in rec:
  assert type(k)is int and 0<=k<768
  g=U[k];s.ge('multi.'+g[0][0],groupPrice(g,items))
