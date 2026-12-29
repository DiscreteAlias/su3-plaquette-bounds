"""Exact necessary consequences of common refinement and spectral lower comparisons."""
from branch25 import weights,F,t,Counter,key,K,G,P,norm,read,product,floor,ceil
from upper19 import pd
def locations():
 for tag,U,n in [('seven',K,6),('R',P,3),('J',G,3)]:
  for g,h in product(U,repeat=2):
   yield tag,g,h,n
def event(s,kt,mark,i,j):
 tag,g,h,n=kt
 assert 0<=i<n and 0<=j<n
 assert mark or g==h
 def cell(v,u,b):return s.k[key(tag,v,u,b,b,g,h)if mark else key(tag,b,b,v,u,g,h)]
 p=cell(i,j,0)
 return p,[(a,b,cell(a,b,1),w[1]) for (a,b),w in sorted(weights(n,i,j).items())]
OCT=[(2,5,'0','.4846699')]
LOW=[(1,3,'0','.3072814')]+OCT+[(1,2,b,a)for b,a in [('.055','.22665'),('.06','.2308314'),('.075','.2431014')]]+[(2,0,b,a)for b,a in [('.01','.0351841'),('.015','.0445124'),('.02','.0523930'),('.025','.0593900'),('.03','.0656777'),('.04','.0768938'),('.05','.0867726'),('.06','.0958945'),('.07','.1040719')]]
def support(s,kt,i,m,l):
 j,B,b,a=LOW[l];b=F(b);a=F(a)
 p,E=event(s,kt,m,i,j)
 return p,[(v,W*((b+int(min(B,kt[3])==d))/a)**2)for c,d,v,W in E if b or d==min(B,kt[3])]
def retained(s,kt,m,i,l,cost):
 assert type(i)is int and type(l)is int and l in range(len(LOW)) and m in (0,1)
 p,E=support(s,kt,i,m,l)
 assert len(cost)==len(E)>0 and all(type(k)is int and k>0 for k in cost)
 row=Counter({p:-1})
 for (v,a),c in zip(E,cost):row[v]+=ceil(a*sum(cost)/c,10**14)
 return norm(row)
gaps=list(map(F,['0','.15344','.21632','.31050','.47025','.36185','.46464']))
def groupsum(s,kt,i,j):
 tag,g,h,n=kt
 return [[s.k[key(tag,i,j,a,b,g,h)]for a in range(n+1)]for b in range(n+1)]
def spatial(s,kt,i,j,z,c,alpha):
 assert all(type(k)is int for k in (i,j,z,c)) and z>0
 z=F(z,10**8);c=F(c,10**8)
 p,E=event(s,kt,1,i,j)
 assert len(E)==len(alpha) and all(type(v)is int and v>0 for v in alpha)
 R=Counter({p:z-3*t[0]**2})
 for b,indices in enumerate(groupsum(s,kt,i,j)):
  factor=c*c/(z+gaps[b])-2*c*int(b==0)
  for a in indices:R[a]+=factor
 for (_,_,v,w),k in zip(E,alpha):
  a=F(k,10**8)
  R[p]+=a;R[v]+=w/(4*a)
 return norm({j:ceil(q,10**15)for j,q in R.items()})
def fixedprice(s,kt):
 tag,g,h,n=kt
 col=lambda a,b:s.k[key(tag,0,0,a,b,g,h)]
 R=Counter({s.k[key(tag,1,1,1,1,g,h)]:61,col(0,0):-4})
 for a in range(1,n+1):
  R[col(0,a)]-=3
  for b in range(1,n+1):R[col(a,b)]+=2
 return norm(R)
def compatible(s,cert,k=1,l=2,e=0,c=0):
 # A_i+B_j is the sum of two nonnegative forms on the doubly nonnegative cone.
 A,B,N=cert
 U=[(r,q)for r,q in product(P,repeat=2)if (3-sum(r),3-sum(q))==(k,l)]
 V=[(g,h)for g,h in product(G,repeat=2)if (g[0],h[0])==(k,l)]
 assert len(A)==len(U) and len(B)==len(V) and len(N)==len(U)
 I=range(4)
 row=Counter()
 for tag,Z,D in [('R',U,A),('J',V,B)]:
  for (g,h),H in zip(Z,D):
   assert len(H)==4 and all(len(v)==4 for v in H)
   for i,j in product(I,repeat=2):
    assert type(H[i][j])is int and H[i][j]==H[j][i]
    row[s.k[key(tag,e,c,i,j,g,h)]]+=H[i][j]
 for a,u in enumerate(A):
  assert len(N[a])==len(B)
  for b,v in enumerate(B):
   Z=N[a][b]
   assert all(type(Z[i][j])is int and Z[i][j]==Z[j][i]>=0 for i,j in product(I,repeat=2))
   assert pd([[u[i][j]+v[i][j]-Z[i][j] for j in I]for i in I])
 if (e,c)==(0,0):
  for i,j in product(range(7),repeat=2):
   if max(i,j)!=6:continue
   a,b=min(i,3),min(j,3)
   L=min(q[a][b]for q in A)+min(q[a][b]for q in B)
   row[s.k[key('seven',0,0,i,j,k,l)]]-=L
 return norm(row)
def add26(s,tag='d26'):
 n0=len(s.rows)
 sites=list(locations())
 assert len(sites)==480
 seen=set()
 def emit(name,d):
  k=tuple(sorted(d.items()))
  if k not in seen:s.ge(name,d);seen.add(k)
 if tag=='d26':
  emit('joint26.input00',compatible(s,read('sep1200')))
  emit('joint26.input0H',compatible(s,read('sep2203'),2,2,0,3))
  for kt in sites:emit('turn26.short',fixedprice(s,kt))
 low,geo=read('price'+tag)
 for num,m,i,l,a in low:
  assert type(num)is int and 0<=num<len(sites)
  emit('low26.'+str(l),retained(s,sites[num],m,i,l,a))
 for num,i,j,z,c,a in geo:
  assert type(num)is int and 0<=num<len(sites)
  emit('turn26.'+sites[num][0],spatial(s,sites[num],i,j,z,c,a))
 print('Row counts',tag,n0,len(s.rows),Counter(s.tags[n0:]),flush=True)
