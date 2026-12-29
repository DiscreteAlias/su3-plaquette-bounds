"""Global low-output costs and local mixed leg positivity with high matched inputs."""
from gram23 import *
def problems(s):
 for tag,U in [('R',P),('J',G)]:
  bins=defaultdict(list)
  for u in U:bins[u[0]if tag=='J'else 3-sum(u)].append(u)
  for k,l in product(K,repeat=2):
   ev=list(product(bins[k],bins[l]));n=len(ev)
   dst=[];src=[];E=[];ix={}
   def output(t,a,b,A,B):
    key0=(t,a,b,A,B)
    if key0 not in ix:
     ix[key0]=len(dst)
     dst.append(s.k[key(t,1,1,A,B,a,b)])
    return ix[key0]
   for r,(a,b)in enumerate(ev+[(k,l)]):
    for i,j in (product(range(3),repeat=2) if r<n else [(3,3),(4,4),(5,5)]):
     ss=len(src);src.append(s.k[key(tag if r<n else 'seven',0,0,i,j,a,b)])
     for (A,B),w in weights(6,i,j).items():
      u=output('seven',k,l,A,B)
      v=output(tag,a,b,min(A,3),min(B,3))if r<n else -1
      E.append((ss,u,v,w))
   yield (tag,k,l,n),src,dst,E
def bill(g,data):
 (tag,k,l,n),src,dst,E=g
 code,c=data
 assert len(c)==len(dst)and all(type(a)is int and a>=0 for a in c)
 assert len(code)==n
 h=[v for V in code for v in squares(V,3)]
 row=Counter()
 for a,j in zip(c,dst):row[j]+=a
 den=[F(0)]*len(src)
 for i,j,r,w in E:
  a=c[j]+(c[r]if r>=0 else 0)
  assert a>0
  den[i]+=w[1]/a
 for i,(j,d) in enumerate(zip(src,den)):
  a=6*t[int(h[i]<0)]**2*h[i]-d*h[i]**2 if i<9*n else 9*t[0]**4/d
  row[j]-=floor(a,10**10)
 return norm(row)
def rejectjoin(s,z,codes):
 L=list(problems(s));assert len(L)==32
 bad={}
 for i,d in codes:
  assert type(i)is int and 0<=i<32 and i not in bad
  row=bill(L[i],d)
  v=sum(c*z[j]for j,c in row.items() if c>0)
  p=-sum(c*z[j]for j,c in row.items() if c<0)
  assert p>v>0
  bad[i]=F(p,v)
 print('Combined mixed prices',len(bad),sorted([(float(v),L[i][0])for i,v in bad.items()],reverse=True))
 return bad
def feasible_join(g,z,vec):
 (tag,k,l,n),src,dst,E=g
 D=10**24;R=10**15
 assert all(type(t0)is int for t0 in vec)and len(vec)==len(E)
 A=[0]*len(src);B=[0]*len(dst)
 for h,(i,j,k0,(w,_))in zip(vec,E):
  q=z[dst[j]]if k0<0 else min(z[dst[j]],z[dst[k0]])
  B[j]+=q*h*h
  if k0>=0:B[k0]+=q*h*h
  A[i]+=h*isqrt(z[src[i]]*q*w.numerator*D**2//w.denominator)
 assert all(a<=R**2*z[j]for j,a in zip(dst,B))
 v,d=t[1].numerator,t[1].denominator
 for h in range(n):
  P=[[z[src[h*9+3*i+j]]for j in range(3)]for i in range(3)]
  S=[[(A[h*9+3*i+j]+A[h*9+3*j+i])*d*d-6*v*v*P[i][j]*D*R for j in range(3)]for i in range(3)]
  assert pd(P) and pd(S)
 assert all(A[i]*d*d>=3*v*v*z[src[i]]*D*R for i in range(n*9,len(src)))
def classify_join(s,z,bad,passed):
 rejected=rejectjoin(s,z,bad);L=list(problems(s));yes=set()
 for i,a in passed:
  assert type(i)is int and i in range(32) and i not in yes
  feasible_join(L[i],z,a)
  yes.add(i)
 assert not yes.intersection(rejected)
 print('Joint leg mixed classifications',len(yes),len(rejected),'undecided',sorted(set(range(32))-yes-rejected.keys()))
 return set(rejected),yes
