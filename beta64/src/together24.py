"""All local and summed leg amplitudes use the same output budgets.
Per group: n local (3,5) and one global (6,12) pairs of PSD tests."""
from join23 import *
from collections import namedtuple
Box=namedtuple('Box','code src dst edges low high pairs sums')
def together(s):
 pa,na,ma,wa=layout(3)
 pb,nb,mb,wb=layout(6)
 assert pa==[(i,min(A,3))for i,A in pb[:5]] and len([a for a,b in pb if a<3])==5
 for tag,U in [('R',P),('J',G)]:
  bins=defaultdict(list)
  for u in U:bins[u[0]if tag=='J'else 3-sum(u)].append(u)
  for k,l in product(K,repeat=2):
   ev=list(product(bins[k],bins[l]));n=len(ev)
   src=[];dst=[];edges=[];low=[];high=[];pairs=[];sums=[]
   def col(t,a,b,i,j):return s.k[key(t,0,0,i,j,a,b)]
   def dest(t,a,b,i,j):return s.k[key(t,1,1,i,j,a,b)]
   for r,(a,b) in enumerate(ev):
    src.extend(col(tag,a,b,i,j)for i,j in product(range(3),repeat=2))
    dst.extend(dest(tag,a,b,i,j)for i,j in product(range(4),repeat=2))
   src.extend(col('seven',k,l,i,j)for i,j in product(range(6),repeat=2))
   dst.extend(dest('seven',k,l,i,j)for i,j in product(range(7),repeat=2))
   for u,v in product(range(12),repeat=2):
    i,A=pb[u];j,B=pb[v]
    w=weights(6,i,j)[A,B]
    ss=9*n+6*i+j;dd=16*n+7*A+B
    if i<3 and j<3:
     assert u<5 and v<5
     for r in range(n):
      si=9*r+3*i+j;di=16*r+4*min(A,3)+min(B,3)
      edges.append((si,dd,di,w))
      low.append(25*r+u*5+v);high.append(12*u+v)
      pairs.append(ss)
    else:
     edges.append((ss,dd,-1,w))
     low.append(-1);high.append(12*u+v)
     pairs.append(ss)
   assert len(edges)==25*n+119
   sums=[i*5+j for i,_ in pa for j,_ in pa]
   yield Box((tag,k,l,n),src,dst,edges,low,high,pairs,sums)
def ptests(B,d):
 (tag,k,l,n),src,dst,E,lo,hi,gv,_=B
 raw,small,u,v,c=d
 assert len(raw)==len(small)==n and len(c)==len(dst)
 assert all(type(a)is int and a>=0 for a in c)
 g=[a for m in raw for a in squares(m,3)]+squares(u,6)
 q=[a for m in small for a in squares(m,5)]
 h=squares(v,12)
 coeff=[6*t[int(w<0)]**2*w for w in g]
 for r,(i,j,e,w)in enumerate(E):
  if e<0:
   assert i==gv[r];b=g[i]+h[hi[r]]
  else:
   b=g[i]+g[gv[r]]+q[lo[r]]+h[hi[r]]
  z=c[j]+(c[e] if e>=0 else 0)
  assert z>0
  coeff[i]-=b*b*w[1]/z
 row=Counter()
 for a,j in zip(c,dst):row[j]+=a
 for a,j in zip(coeff,src):row[j]-=floor(a,10**10)
 return norm(row)
def sym(A,b):
 return [[A[b*i+j]+A[b*j+i] for j in range(b)] for i in range(b)]
def checked(B,z,y):
 (tag,k,l,n),src,dst,E,lo,hi,gv,_=B
 D=10**25;V=10**16
 assert len(y)==len(E)and all(type(x)is int for x in y)
 loads=[0]*len(dst);A=[0]*len(src);U=[0]*(n*25);H=[0]*144
 # Check both symmetry under leg exchange and compatible count margins.
 for base0,a,b in [(src,3,6),(dst,4,7)]:
  for r in range(n+1):
   d=a if r<n else b
   assert all(z[base0[r*a*a+i*d+j]]==z[base0[r*a*a+j*d+i]] for i,j in product(range(d),repeat=2))
  for i,j in product(range(a),repeat=2):
   left=sum(z[base0[r*a*a+i*a+j]]for r in range(n))
   right=sum(z[base0[n*a*a+u*b+v]]for u,v in product(range(b),repeat=2)if min(u,3)==i and min(v,3)==j)
   assert left==right
 for r,((i,j,e,(w,_)),b)in enumerate(zip(E,y)):
  cap=z[dst[j]]
  if e>=0:cap=min(cap,z[dst[e]])
  loads[j]+=cap*b*b
  val=b*isqrt(z[src[i]]*cap*w.numerator*D**2//w.denominator)
  H[hi[r]]+=val;A[gv[r]]+=val
  if e>=0:
   loads[e]+=cap*b*b;U[lo[r]]+=val;A[i]+=val
 assert all(a<=V*V*z[q] for q,a in zip(dst,loads))
 v,d=t[1].numerator,t[1].denominator
 for r in range(n+1):
  a,b=(3,5)if r<n else (6,12)
  p=[[z[src[9*r+a*i+j]]for j in range(a)] for i in range(a)]
  T=sym(A[9*r:],a)
  S=[[T[i][j]*d*d-6*v*v*p[i][j]*D*V for j in range(a)]for i in range(a)]
  assert pd(p)and pd(S)and pd(sym(U[25*r:] if r<n else H,b)),(B.code,r)
def addfull(s,records):
 L=list(together(s))
 for i,rec in records:
  assert type(i)is int and 0<=i<32
  s.ge('tied24.'+L[i].code[0],ptests(L[i],rec))
def classifyall(s,z,yes,no):
 L=list(together(s))
 assert len(L)==32
 win=set();fail={}
 for i,y in yes:
  assert type(i)is int and i in range(32) and i not in win
  checked(L[i],z,y);win.add(i)
 for i,v in no:
  assert type(i)is int and i in range(32) and i not in fail and i not in win
  row=ptests(L[i],v)
  a=sum(c*z[j]for j,c in row.items()if c>0)
  b=sum(-c*z[j]for j,c in row.items()if c<0)
  assert b>a>0
  fail[i]=F(b,a)
 print('Combined positivity',len(win),len(fail),'unknown',sorted(set(range(32))-win-fail.keys()))
 print('Peak rows',sorted([(float(r),L[i].code)for i,r in fail.items()],reverse=True)[:12])
 return win,fail
