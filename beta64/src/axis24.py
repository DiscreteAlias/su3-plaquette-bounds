"""The second bond cut with fixed ordered leg inputs at a diagonal exterior."""
from together24 import *
def diag(s):
 for name,U,b in [('seven',K,6),('R',P,3),('J',G,3)]:
  for g in U:
   for i,j in product(range(b),repeat=2):
    src=s.k[key(name,0,0,i,j,g,g)]
    dst=[(s.k[key(name,1,1,u,v,g,g)],w)for (u,v),w in weights(b,i,j).items()]
    yield (name,g,i,j),src,dst
def single(s,z):
 fails=[];passes=[];D=10**27
 for code,i,dst in diag(s):
  a=sum(isqrt(z[j]*w[0].numerator*D*D//w[0].denominator) for j,w in dst)
  b=sum(1+isqrt(z[j]*w[1].numerator*D*D//w[1].denominator) for j,w in dst)
  req=9*t[0]**4*z[i]*D*D
  if b*b<req:fails.append((req/(b*b),code))
  else:
   assert a*a>=9*t[1]**4*z[i]*D*D
   passes.append((9*t[1]**4*z[i]*D*D/(a*a),code))
 print('axis singles',len(fails),Counter(z[0]for _,z in fails),len(passes),max(float(y) for y,g in passes))
 for tag in ('seven','R','J'):
  print('worst',tag,[(float(q),g)for q,g in sorted(fails,reverse=True)if g[0]==tag][:5])
 return fails
def axisgroups(s):
 for name,U,b in [('seven',K,6),('R',P,3),('J',G,3)]:
  for g in U:
   inputs=list(product(range(b),repeat=2))
   src=[s.k[key(name,0,0,i,j,g,g)] for i,j in inputs]
   lab=sorted(set().union(*(weights(b,i,j) for i,j in inputs)))
   dst=[s.k[key(name,1,1,i,j,g,g)]for i,j in lab]
   W=[{lab.index(a):w for a,w in weights(b,i,j).items()}for i,j in inputs]
   yield name,(src,dst,W)
def axisrow(g,code):
 src,dst,W=g
 assert len(dst)==len(code) and all(type(a)is int and a>0 for a in code)
 row=Counter()
 for j,c in zip(dst,code):row[j]+=c
 for i,w in zip(src,W):
  d=sum(v[1]/code[a] for a,v in w.items())
  row[i]-=floor(9*t[0]**4/d,10**11)
 return norm(row)
def verifyaxis(s,z,data):
 gs=list(axisgroups(s));assert len(data)==len(gs)==32
 bad=[];passed=[]
 for i,((name,g),(mode,d))in enumerate(zip(gs,data)):
  if mode=='reject':
   row=axisrow(g,d)
   paid=sum(v*z[j]for j,v in row.items()if v>0)
   req=sum(-v*z[j]for j,v in row.items()if v<0)
   assert req>paid>0
   bad.append((F(req,paid),name,i))
  else:
   assert mode=='pass'
   src,dst,W=g;D=10**24;V=10**15
   load=[0]*len(dst);p=0
   for h,w in zip(src,W):
    u=0
    for j in sorted(w):
     a=d[p];p+=1
     assert type(a)is int and a>=0
     load[j]+=a
     b=w[j][0]
     u+=isqrt(z[dst[j]]*a*b.numerator*D**2//(V*b.denominator))
    assert u*u>=9*t[1]**4*z[h]*D**2
   assert max(load)<=V and len(d)==p
   passed.append(i)
 print('Axis allocations',len(bad),len(passed),Counter(name for _,name,i in bad),[(float(a),i)for a,n,i in sorted(bad,reverse=True)[:9]],'pass',passed)
 return bad
def addaxis(s,data):
 L=list(axisgroups(s))
 for i,c in data:
  assert type(i)is int and 0<=i<32
  s.ge('axis24.'+L[i][0],axisrow(L[i][1],c))
def axisboxes(s):
 for tag,U,b in [('seven',K,6),('R',P,3),('J',G,3)]:
  for i,j in combinations_with_replacement(range(b),2):
   if i==j:continue
   w=weights(b,i,j)
   src=[];dst=[]
   for g,h in product(U,repeat=2):
    src.append(s.k[key(tag,0,0,i,j,g,h)])
    dst.append([s.k[key(tag,1,1,A,B,g,h)] for A,B in w])
   yield (tag,i,j,len(U)),src,dst,list(w.values())
def auxrow(M,dat):
 # external two-coordinate test paired with integral support costs
 (tag,i,j,n),src,dst,W=M
 u,v,a,b,c1,c2,c3=dat
 assert all(type(x)is int for x in (u,v,a,b)) and 0<=u<v<n and a>0 and b>0
 row=Counter()
 for r,mu,prices in ((n*u+u,a*a,c1),(n*u+v,2*a*b,c2),(n*v+v,b*b,c3)):
  assert src[r]==src[r%n*n+r//n] and dst[r]==dst[r%n*n+r//n]
  assert len(prices)==len(W) and all(type(x)is int and x>0 for x in prices)
  d=6*t[0]**2
  for c,j,w in zip(prices,dst[r],W):
   row[j]+=mu*c
   d-=w[1]*10**10/c
  row[src[r]]-=mu*floor(d*10**10,10**8)
 return norm(row)
def addpairs(s,rec):
 L=list(axisboxes(s))
 for k,v in rec:
  assert type(k)is int and 0<=k<len(L)
  s.ge('vpair24.'+L[k][0][0],auxrow(L[k],v))
def paircount(s,z,store=False):
 D=10**26
 res=[];wins=[];open0=[];singlefail=[];tot=0
 for k,M in enumerate(axisboxes(s)):
  (tag,i,j,n),src,dst,W=M
  def data(a):
   p=z[src[a]]
   def root(x,w):return isqrt(x*p*w.numerator*D*D//w.denominator)
   return (sum(root(z[q],w[0])for q,w in zip(dst[a],W))-3*t[1]**2*p*D,
           sum(1+root(z[q],w[1])for q,w in zip(dst[a],W))-3*t[0]**2*p*D)
  vals=[data(a)for a in range(n*n)]
  for u,v in combinations_with_replacement(range(n),2):
   if u==v:continue
   tot+=1
   A,B,C=[vals[x]for x in (u*n+u,u*n+v,v*n+v)]
   if min(A[1],C[1])<0:singlefail.append((tag,i,j,u,v))
   elif min(A[0],C[0])>=0 and (B[0]>=0 or B[0]**2<=A[0]*C[0]):wins.append((tag,i,j,u,v))
   elif B[1]<0 and B[1]**2>A[1]*C[1]:res.append((B[1]**2/(A[1]*C[1]),(tag,i,j,u,v)))
   else:open0.append((tag,i,j,u,v))
 assert not open0
 print('Copositivity',tot,'diagonal rejected',len(singlefail),'new fails',len(res),'passes',len(wins),'peak',[(float(a),c) for a,c in sorted(res,reverse=True)[:4]])
 return res,singlefail,wins
