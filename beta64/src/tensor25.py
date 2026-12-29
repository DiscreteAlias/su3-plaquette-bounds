"""Direct rational two-reflection witness. Each amplitude is signed, with unit 10^-24."""
from twocut24 import *
PREC=10**24
def indices(s,mark=False):
 from harmonic21 import conditional
 it=iter(conditional(s))
 for k,(name,r,b,n,m,E,X)in enumerate(boxes(s)):
  if mark:
   M=[]
   for _ in X:
    tag,(src,dst,W)=next(it)
    assert tag==name and len(src)==b*b and len(dst)==m*m
    M.append((tag,b,src,dst,W))
   X=M
  pairs=layout(b)[0]
  U=[K,P,G][k]
  if mark:
   for (_,_,src,dst,_),(g,h)in zip(X,product(U,repeat=2),strict=True):
    assert src==[s.k[key(name,i,j,0,0,g,h)] for i,j in product(range(b),repeat=2)]
    assert dst==[s.k[key(name,a,c,1,1,g,h)] for a,c in product(range(m),repeat=2)]
  side=list(K) if k==0 else [3-sum(x) for x in P]if k==1 else [x[0]for x in G]
  yield (name,r,b,n,m,E,X,pairs,side)
def arrays(s,z,amps,mark=False):
 assert len(amps)==3
 for A,(name,r,b,n,m,E,X,pairs,side)in zip(amps,indices(s,mark),strict=True):
  assert len(A)==r*r and all(len(row)==n*n and all(type(a)is int for a in row) for row in A)
  assert all([i*m+j for i in range(m)for j in range(m)]==list(range(len(e[3])))for e in X)
  P0=[[z[i]for i in q[2]]for q in X]
  Q0=[[z[i]for i in q[3]]for q in X]
  assert all(min(row)>0 for row in P0+Q0)
  C0=[[0]*(b*b) for _ in A]
  costs=[]
  for u,row in enumerate(A):
   h=[]
   for a,(i,j,(w,_)) in zip(row,E):
    C0[u][i]+=a
    h.append(F(a*a*z[s.one]**2,PREC**2*P0[u][i])/w)
   costs.append(h)
  yield name,r,b,n,m,E,X,pairs,side,A,P0,Q0,C0,costs
def matrices(flat,n):
 assert len(flat)==n*n
 return [flat[j:j+n]for j in range(0,n*n,n)]
def checkboth(s,z,amps,linked=True,mark=False,boosted=False):
 tot=0;nt=0;count=0;link=0
 top=F(0);globalpeak=F(0)
 for k,(name,r,b,n,m,E,X,pairs,side,A,P0,Q0,C0,costs) in enumerate(arrays(s,z,amps,mark)):
  S0=[];p,d=t[1].numerator,t[1].denominator
  for row,src in zip(C0,P0):
   S0.append([a*d*d*z[s.one]-3*p*p*PREC*v for a,v in zip(row,src)])
  for code,dim0,H in [('input',b,P0),('sum',b,S0),('raw',n,A)]:
   if mark:
    assert all(min(v)>=0 for v in H),(name,code,'entry')
    joined=combine(H,r,dim0)
    assert positive(joined,max(map(max,joined))),(name,code,'joined')
    if code!='input':nt+=1
    continue
   for idx,row in enumerate(H):
    assert pd(matrices(row,dim0)),(name,'leg',code,idx)
   for idx,row in enumerate(zip(*H)):
    assert pd(matrices(list(row),r)),(name,'exterior',code,idx)
   if code!='input':nt+=len(H)+len(H[0])
  if boosted:extra(z[s.one],mark,name,r,b,n,A,P0,C0,pairs)
  peak=F(0);tot+=len(E)*r*r
  for q,load in zip(Q0,costs):
   used=[F(0)]*(m*m)
   for (i,j,w),a in zip(E,load):used[j]+=a
   assert all(b1<=a for a,b1 in zip(q,used))
   peak=max(peak,max(c/y for c,y in zip(used,q)))
   count+=len(used)
  top=max(top,peak)
  print('TWO CUTS',name,'leg',r*r,'x',b,n,'exterior',b*b+n*n,'x',r,'maximum local load',float(peak),'signed negative',sum(x<0 for row in A for x in row))
  if k==0:
   globalE=E;gA=A;gP=P0;gQ=Q0;gCost=costs
   continue
  if not linked:continue
  assert pairs==[(i,min(a,3))for i,a in layout(6)[0][:5]]
  for ir,(a,c) in enumerate(product(K,repeat=2)):
   ids=[i for i,(g,h)in enumerate(product(side,repeat=2))if (g,h)==(a,c)]
   for i,j in product(range(3),repeat=2):
    assert sum(P0[l][3*i+j]for l in ids)==gP[ir][6*i+j]
   for u,v in product(range(4),repeat=2):
    assert sum(Q0[l][4*u+v]for l in ids)==sum(gQ[ir][7*h+d0]for h,d0 in product(range(7),repeat=2)if(min(h,3),min(d0,3))==(u,v))
   used=[F(0)]*49
   for h,(i,j,w)in enumerate(globalE):
    u,v=divmod(h,12)
    if max(u,v)<5:
     assert E[5*u+v][2]==w
     assert sum(A[l][5*u+v]for l in ids)==gA[ir][h],(name,a,c,u,v)
     used[j]+=sum(costs[l][5*u+v]for l in ids)
     link+=1
    else:used[j]+=gCost[ir][h]
   assert all(a1<=q for a1,q in zip(used,gQ[ir])),(name,ir)
   globalpeak=max(globalpeak,max(a1/q for a1,q in zip(used,gQ[ir])))
  print('COUNTS AND SHARED OUTPUT BUDGETS PASS',name,float(globalpeak))
 print('DIRECT WITNESS totals',tot,nt,count,link,'maxima',float(top),float(globalpeak))
 assert (tot,nt,count,link)==(13904,6 if mark else 1208,8208,800 if linked else 0)
 return top,globalpeak
def combine(X,r,n):
 return [[X[g*r+h][i*n+j]for h,j in product(range(r),range(n))]for g,i in product(range(r),range(n))]
from verify21 import positive
def extra(unit,mark,name,r,b,n,A,P0,C0,pairs):
 from branch25 import branch,ratio
 from math import lcm
 def check(H,d,combined,code):
  if combined:
   M=combine(H,r,d)
   assert positive(M,max(map(max,M))), (name,mark,code,'block')
  else:
   for a,row in enumerate(H):assert pd(matrices(row,d)),(name,mark,code,a)
 th=3*t[1]**2
 vx=[branch(b,i)[a]for i,a in pairs];px=[i for i,a in pairs]
 h=F(499,100)
 assert h*th<F('3.00442')
 D0=lcm(*(w.denominator for w in vx))
 r0=[int(w*D0)for w in vx]
 # alpha = h D + r r' (C - (1+h) theta P)
 out=[]
 for D,C,P in zip(A,C0,P0):
  mm=[h.denominator*th.denominator*unit*v-(h.denominator+h.numerator)*th.numerator*PREC*p for p,v in zip(P,C)]
  out.append([h.numerator*D0*D0*unit*th.denominator*D[i*n+j]+r0[i]*r0[j]*mm[px[i]*b+px[j]] for i,j in product(range(n),repeat=2)])
 check(out,n,mark,'projected IO')
 # beta = h sum_A D_B + r_B (C - (1+h) theta P), also with both orders swapped.
 for i,j0 in product(range(b),range(n)):
  j,B=pairs[j0]
  h=ratio(b,j,B,1)
  assert h*th<(F('2.30681')if h>2 else F('.65591'))
  V=[]
  for D,C,P in zip(A,C0,P0):
   pos=i*b+j
   val=sum(D[u*n+j0]for u,k in enumerate(px)if k==i)
   V.append(h.numerator*D0*unit*th.denominator*val+r0[j0]*(h.denominator*th.denominator*unit*C[pos]-(h.denominator+h.numerator)*th.numerator*PREC*P[pos]))
  if mark:assert min(V)>=0,(name,'projected scalar',i,j0)
  else:assert pd(matrices(V,r)),(name,'projected exterior',i,j0)
 print('BRANCH LIFT PASS',name,'marks' if mark else 'legs','raw',1 if mark else r*r,'marginal',r*r*b*n if mark else b*n)
