"""Directed root checks on 480 families of simultaneous allocations."""
from projectgroups21 import *
from math import isqrt
from collections import Counter
def check_plans(s,z,plans):
 groups=list(conditional(s))
 assert len(plans)==len(groups)==480
 bad=[];num=0;ncap=0;npair=0;peak=F(0)
 D=10**22;T0=10**13
 for i,((tag,(src,dst,W)),u) in enumerate(zip(groups,plans)):
  lo=6 if tag=='seven' else 3
  pairs=list(product(range(lo),repeat=2))
  labels=sorted({v for a,b in pairs for v in weights(lo,a,b)})
  assert len(src)==len(pairs) and len(labels)==len(dst)
  q=[0]*len(dst)
  idx=0;failed=False
  for j,((a,b),p) in enumerate(zip(pairs,src)):
   w=weights(lo,a,b);m=0
   assert {labels[r]for r in W[j]}==set(w)
   for h in sorted(W[j]):
    w0,w1=w[labels[h]]
    assert 0<w0<=w1<=W[j][h][1]
    n=u[idx];idx+=1
    assert type(n)is int and n>=0
    q[h]+=n
    m+=isqrt((w0.numerator*n*z[dst[h]]*D*D)//(w0.denominator*T0))
   num+=1
   if m*m<9*t[1]**4*z[p]*D**2:failed=True
   if m:peak=max(peak,9*t[1]**4*z[p]*D**2/(m*m))
  assert idx==len(u) and max(q)<=T0
  npair+=idx;ncap+=len(q)
  if failed:bad.append(i)
 print('Ordered allocations:',num,ncap,npair,'unresolved',len(bad),'peak required',float(peak))
 return set(bad)
def reject(s,z,rec):
 groups=list(conditional(s))
 L=[q for tag,q in groups]
 gaps=[];kinds=Counter()
 for i,c in rec:
  assert type(i)==int and 0<=i<480
  row=prices20.support(s,L,(i,c))
  B0=sum(v*z[p] for p,v in row.items() if v>0)
  C0=-sum(v*z[p]for p,v in row.items() if v<0)
  assert C0>B0>0
  gaps.append((F(C0,B0),i));kinds[groups[i][0]]+=1
 assert len(set(i for p,i in gaps))==len(gaps)
 r,i=max(gaps)
 print('Ordered rejections',len(rec),kinds,'largest ratio',float(r),i)
 return {j for _,j in gaps},r
