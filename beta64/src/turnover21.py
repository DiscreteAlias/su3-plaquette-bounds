"""Resolve equal inputs on the two legs instead of the parallel marks."""
from harmonic21 import *
from squeeze20 import weights
from math import isqrt
def diagonal(s):
 for tag,U,b in [('seven',K,6),('R',P,3),('J',G,3)]:
  for g,h in product(U,repeat=2):
   def entry(i,j,a,b):return s.k[key(tag,i,j,a,b,g,h)]
   src=[];dst={};W=[]
   for i in range(b):
    src.append(entry(0,0,i,i))
    row=defaultdict(F)
    for (u,p),(v,q) in product(spread(i),spread(i)):
     a0,b0=coarse(u,b),coarse(v,b)
     dst.setdefault((a0,b0),entry(1,1,a0,b0))
     row[a0,b0]+=p*q
    W.append(row)
   lab=sorted(dst);ix={k:i for i,k in enumerate(lab)}
   terms=[{ix[k]:(None,p)for k,p in row.items()}for row in W]
   yield tag,g,h,lab,(src,[dst[k] for k in lab],terms)
def single(s,z):
 bad=[];n=0;hi=10**25
 for r,(tag,g,h,lab,(src,dst,W)) in enumerate(diagonal(s)):
  for i,j in enumerate(src):
   row=weights(len(src),i,i)
   assert {lab[w] for w in W[i]}==set(row)
   lo=up=0
   for l in W[i]:
    a,b=row[lab[l]]
    assert 0<a<=b<=W[i][l][1]
    v=z[dst[l]]*hi*hi
    lo+=isqrt(a.numerator*v//a.denominator)
    up+=isqrt(b.numerator*v//b.denominator)+1
   n+=1
   if lo**2<9*t[1]**4*z[j]*hi**2:
    assert up**2<9*t[0]**4*z[j]*hi**2
    ratio=9*t[0]**4*z[j]*hi**2/up**2
    bad.append((ratio,r,i,tag,g,h, F(z[j],z[s.one])))
 print('Exact leg-input projections',n,len(bad),len(set(r for _,r,*q in bad)),Counter(b[3]for b in bad),Counter(b[2]for b in bad))
 for u in sorted(bad,reverse=True)[:4]:print('leg',float(u[0]),u[1:-1],float(u[-1]))
 return bad
