"""Classification when each ordered input may use all of every output."""
from mixed22 import *
from cross22 import gap
def bracket(grp,z):
 _,b,src,dst,W=grp
 D=10**24;l=[];u=[]
 for p,row in zip(src,W):
  a=g=0
  for j,(lo,hi)in row.items():
   m=z[p]*z[dst[j]]*D**2
   a+=isqrt(lo.numerator*m//lo.denominator)
   g+=isqrt(hi.numerator*m//hi.denominator)+1
  l.append(a);u.append(g)
 return D,l,u
def verifyrelax(s,z,data,full):
 L=list(mixed(s));assert len(data)==len(L)==480
 simple=set();bad=set();unk=set();D2=10**14
 for k,((mode,v),grp) in enumerate(zip(data,L)):
  if mode=='skip':
   assert k not in full
   continue
  assert k in full
  _,b,src,dst,W=grp
  D,lo,hi=bracket(grp,z)
  if mode=='reject':
   assert len(v)==b and all(len(a)==b and all(type(g)is int for g in a) for a in v)
   h=[sum(g*y for g,y in zip(a,c))for a in v for c in v]
   cost=sum(abs(g)*w for g,w in zip(h,hi))
   require=3*t[0]**2*D*sum(g*z[p]for g,p in zip(h,src))
   assert require>cost
   bad.add(k)
  elif mode=='pass':
   assert len(v)==b*b and all(type(y)is int and abs(y)<=D2 for y in v)
   m=[y*w for y,w in zip(v,lo)];n,d=t[1].numerator,t[1].denominator
   P=[[z[src[i*b+j]] for j in range(b)]for i in range(b)]
   assert pd(P) and pd([[(m[i*b+j]+m[j*b+i])*d*d-6*D*D2*n*n*P[i][j]for j in range(b)]for i in range(b)])
  else:
   assert mode=='unknown'
   unk.add(k)
  for i in range(b):
   for j in range(i):
    if gap(s,z,grp,i,j,1)>1:simple.add(k)
 assert simple<=bad
 print('Private outputs fail',len(bad),Counter(L[i][0] for i in bad),'two labels equal',len(simple),'new from sharing',len(full-bad-unk),Counter(L[i][0]for i in full-bad-unk),'unresolved',len(unk))
 print('Examples from sharing',sorted(full-bad-unk)[:15])
 return bad,unk
