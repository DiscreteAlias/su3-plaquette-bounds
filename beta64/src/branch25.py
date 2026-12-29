"""Ordered one-branch demands in either orientation. All comparisons rational."""
from twocut24 import *
from squeeze20 import L as labels,step,coarse,dim
@lru_cache(None)
def branch(b,j):
 d=Counter()
 for u in step(labels[j],False):
  d[coarse(u,b)]+=F(dim(*u),3*dim(*labels[j]))
 assert sum(d.values())==1
 return d
def ratio(b,j,B,tier):
 if tier==0:return F(109,100)
 if (j,B)in [(1,2),(2,min(5,b))]:return F(383,100)
 return F(109,100)
@lru_cache(None)
def data(b,i,j,B,tier):
 r=branch(b,j)[B]
 h=ratio(b,j,B,tier)
 # After rescaling the RHS to theta sqrt(p).
 out=[]
 for (u,v),(w,W)in weights(b,i,j).items():
  a=(1+(h/r if B==v else 0))/(1+h)
  out.append((u,v,a*a*w,a*a*W))
 return out
def demands(s,tier=0):
 for name,U,b in [('seven',K,6),('R',P,3),('J',G,3)]:
  for mode,events in [('mark',product(U,repeat=2)),('leg',[(v,v)for v in U])]:
   for g,h in events:
    def loc(i,j,a):return s.k[key(name,i,j,a,a,g,h) if mode=='mark' else key(name,a,a,i,j,g,h)]
    for i,j in product(range(b),repeat=2):
     p=loc(i,j,0)
     for B in sorted(branch(b,j)):
      yield (mode,name,g,h,i,j,B),p,[(loc(A,D,1),l,d)for A,D,l,d in data(b,i,j,B,tier)]
def classify(s,z,tier=0):
 eps=10**26;seen=Counter();failed=Counter();top=[];bad=[]
 def rt(v):return isqrt((v.numerator*eps**2)//v.denominator)
 for k,(key0,p,arr)in enumerate(demands(s,tier)):
  tag=key0[:2];seen[tag]+=1
  rhs=sum(1+rt(v*z[j])for j,w,v in arr)
  lhs=9*t[0]**4*z[p]*eps**2
  if lhs>rhs**2:
   failed[tag]+=1
   bad.append(k);top.append((lhs/rhs**2,key0))
  else:assert sum(rt(w*z[j])for j,w,v in arr)**2>=9*t[1]**4*z[p]*eps**2
 assert sum(seen.values())==8820
 print('projected individual tests',tier,'of',dict(seen),'excluded',len(bad),dict(failed))
 for tag in seen:
  v=[x for x in top if x[1][:2]==tag]
  if v:
   a,c=max(v);print('worst squared root comparison',float(a),c)
 return bad
def branchrow(d,price):
 label,p,arr=d
 assert len(price)==len(arr)and all(type(k)is int and k>0 for k in price)
 vals=Counter({p:-floor(9*t[0]**4,10**18)})
 for (j,l,v),k in zip(arr,price):vals[j]+=ceil(v*sum(price)/k,10**15)
 return norm(vals)
def apply(s,rec,tier):
 D=list(demands(s,tier))
 for k,c in rec:
  assert type(k)is int and k in range(len(D))
  s.ge('projection25.'+'.'.join(D[k][0][:2]),branchrow(D[k],c))
