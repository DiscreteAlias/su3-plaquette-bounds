"""Matrix-valued directed insertion at fixed signed exteriors.
No projection of a pair of unequal input labels is assumed positive on its own.
"""
from cases22 import *
from upper19 import pd
def mixed(s):
 for tag,U,b in [('seven',K,6),('R',P,3),('J',G,3)]:
  for g,h in product(U,repeat=2):
   def col(i,j,a,d):return s.k[key(tag,i,j,a,d,g,h)]
   src=[col(0,0,i,j)for i,j in product(range(b),repeat=2)]
   W=[weights(b,i,j) for i,j in product(range(b),repeat=2)]
   lab=sorted(set().union(*W))
   dst=[col(1,1,a,d)for a,d in lab]
   ix={v:k for k,v in enumerate(lab)}
   wt=[{ix[v]:w for v,w in row.items()}for row in W]
   yield tag,b,src,dst,wt
def support22(grp,code):
 tag,b,src,dst,W=grp
 V,c=code
 assert len(V)==b and all(len(row)==b and all(type(x)is int for x in row) for row in V)
 assert len(c)==len(dst) and all(type(x)is int and x>0 for x in c)
 Q=Counter()
 for cost,q in zip(c,dst):Q[q]+=cost
 for (i,j),p,wt in zip(product(range(b),repeat=2),src,W):
  h=sum(x*y for x,y in zip(V[i],V[j]))
  m=sum(w[1]/c[d] for d,w in wt.items())
  Q[p]-=floor(6*t[int(h<0)]**2*h-m*h*h,10**12)
 return norm(Q)
def mixedrows(s,rec):
 L=list(mixed(s))
 for k,code in rec:
  assert type(k)is int and 0<=k<480
  s.ge('mixedleg.'+L[k][0],support22(L[k],code))
def feasible22(z,grp,data):
 tag,b,src,dst,W=grp
 V=10**14;D=10**22
 m=[0]*len(dst);a=[];idx=0
 for p,row in zip(src,W):
  v=0
  for q in sorted(row):
   l,h=row[q]
   x=data[idx];idx+=1
   assert type(x)is int
   m[q]+=x*x
   v+=x*isqrt(z[p]*z[dst[q]]*l.numerator*D**2//l.denominator)
  a.append(v)
 assert idx==len(data) and max(m)<=V**2
 # Symmetrize these signed amplitudes. Compare to an upper bound for the
 # scalar multiplying the positive semidefinite (00) input matrix.
 n,d=t[1].numerator,t[1].denominator
 P=[[z[src[b*i+j]]for j in range(b)]for i in range(b)]
 S=[[(a[b*i+j]+a[b*j+i])*d*d-6*V*D*n*n*P[i][j] for j in range(b)]for i in range(b)]
 return pd(P) and pd(S)
def classify22(s,z,data):
 L=list(mixed(s))
 assert len(data)==len(L)==480
 bad=set();rat=[];holes=[]
 for k,(grp,(mode,v)) in enumerate(zip(L,data)):
  if mode=='reject':
   r=support22(grp,v)
   a=sum(-c*z[j]for j,c in r.items() if c<0)
   b=sum(c*z[j]for j,c in r.items()if c>0)
   assert a>b>0,(k,float(a/b))
   bad.add(k);rat.append((F(a,b),k))
  elif mode=='pass':assert feasible22(z,grp,v),k
  else:
   assert mode=='unknown';holes.append(k)
 print('MIXED rejected',len(bad),Counter(L[k][0]for k in bad),'max',[(float(r),k)for r,k in sorted(rat,reverse=True)[:3]],'undecided',len(holes),holes[:18])
 return bad,holes
