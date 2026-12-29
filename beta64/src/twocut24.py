"""The two bond cuts in a single exterior resolution."""
from gram23 import *
def boxes(s):
 L=list(mixed(s))
 for name,U,a,b in [('seven',K,0,16),('R',P,16,80),('J',G,80,480)]:
  X=L[a:b];t0=len(U)
  assert len(X)==t0*t0 and all(q[0]==name for q in X)
  _,l,_,_,_=X[0]
  _,n,m,E=dims(X[0])
  assert all(dims(q)[3]==E for q in X)
  yield (name,t0,l,n,m,E,X)
def grids(blk,rec):
 name,r,b,n,m,E,X=blk
 g,h,q,t0,c=rec
 def expand(a,d,k):
  assert len(a)==k
  return [squares(u,d)for u in a]
 G=expand(g,b,r*r);H=expand(h,r,b*b);Q=expand(q,n,r*r);T=expand(t0,r,n*n)
 assert len(c)==r*r and all(len(v)==m*m and all(type(y)is int and y>0 for y in v)for v in c)
 row=Counter()
 for a,(_,_,src,dst,_) in enumerate(X):
  for j,v in zip(dst,c[a]):row[j]+=v
  ih=[x+z[a] for x,z in zip(G[a],H)]
  d=[6*t[int(y<0)]**2*y for y in ih]
  for k,(i,j,w) in enumerate(E):
   u=ih[i]+Q[a][k]+T[k][a]
   d[i]-=w[1]*u*u/c[a][j]
  for j,w in zip(src,d):row[j]-=floor(w,10**9)
 return norm(row)
def blockpass(B,z,v):
 name,r,b,n,m,E,X=B;D=10**25;V=10**15
 assert len(v)==r*r
 Y=[];P=[]
 for a,(row,(_,_,src,dst,_))in enumerate(zip(v,X)):
  assert len(row)==n*n and all(type(c)is int for c in row)
  cost=[0]*(m*m);y=[]
  at=a%r*r+a//r
  for I,cols in [(b,src),(m,dst)]:
   assert all(z[q]==z[cols[i%I*I+i//I]]for i,q in enumerate(cols))
  assert X[at][2:4]==X[a][2:4]
  for c,(i,j,(w,_))in zip(row,E):
   cost[j]+=c*c
   y.append(c*isqrt(z[src[i]]*z[dst[j]]*w.numerator*D*D//w.denominator))
  assert max(cost)<=V*V
  Y.append(y);P.append([z[j] for j in src])
 def tr(i,d):return (i%d)*d+i//d
 p,q=t[1].numerator,t[1].denominator
 Y=[[Y[a][i]+Y[a][tr(i,n)]+Y[tr(a,r)][i]+Y[tr(a,r)][tr(i,n)]for i in range(n*n)]for a in range(r*r)]
 S=[]
 for a in range(r*r):
  row=[-12*p*p*D*V*d for d in P[a]]
  for k,(i,j,w)in enumerate(E):row[i]+=q*q*Y[a][k]
  S.append(row)
 for mat,l in ((P,b),(S,b),(Y,n)):
  assert all(pd([u[i:i+l] for i in range(0,l*l,l)])for u in mat)
  assert all(pd([u[i:i+r] for i in range(0,r*r,r)])for u in zip(*mat))
def bothcheck(s,z,dat):
 assert len(dat)==3
 res=[]
 for B,(mode,data)in zip(boxes(s),dat):
  if mode=='reject':
   r=grids(B,data)
   a=sum(c*z[j]for j,c in r.items()if c>0)
   b=sum(-c*z[j]for j,c in r.items()if c<0)
   assert b>a>0
   print('BOTH CUTS EXCLUDE',B[0],float(F(b,a)));res.append(F(b,a))
  elif mode=='pass':
   blockpass(B,z,data);print('BOTH CUTS REALIZED',B[0]);res.append(0)
  else:raise AssertionError
 return res
