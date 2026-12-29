"""Rational replay of projected points and simultaneous matrix tests."""
from pair19 import *
from math import isqrt
def lincheck(s,z,tag):
 assert len(z)==len(s.k) and all(type(x)==int and x>=0 for x in z)
 n=z[s.one]
 assert n>0 and all(zz<=a*n for a,zz in zip(s.limits,z))
 def val(d):return sum(c*z[i]for i,c in d.items())
 assert not any(val(d)for d in s.eq)
 bad=Counter(key for d,key in zip(s.rows,s.tags) if val(d)<0)
 assert not bad,bad
 v=F(z[s.y],n)
 print('PRIMAL',tag,'n',len(z),len(s.eq),len(s.rows),'y',float(v),'u',float(t[1]+v*delta[1]))
 return v
def pd(M):
 # Fraction-free leading principal determinants, testing strict positivity.
 m=[list(row)for row in M]
 n=len(m);prev=1
 assert all(type(m[i][j])==int and m[i][j]==m[j][i] for i in range(n)for j in range(n))
 for k in range(n):
  a=m[k][k]
  if a<=0:return False
  for i in range(k+1,n):
   for j in range(i,n):
    z=m[i][j]*a-m[i][k]*m[k][j]
    q,r=divmod(z,prev);assert not r
    m[i][j]=m[j][i]=q
  prev=a
 return True
def conecheck(s,z):
 m=z[s.one];fail=[]
 for j,(k,pairs) in enumerate(s.cones):
  # Strengthened leading coefficient vs the relaxed ones, the displayed w are outward.
  b=10**28
  def low(w):return isqrt((w.numerator*b*b)//w.denominator)
  a=sum(low(w*z[j0])for j0,w in pairs)
  if a*a < 9*t[1]**4*z[k]*b*b:fail.append(j)
 h=[k for k,v in s.families.items()if not pd([[z[i]for i in row]for row in v])]
 print('open input & leg tests',len(s.cones),len(s.families),'inconclusive',len(fail),len(h))
 return fail,h
def full(s,z,strict=True):
 m=z[s.one]
 def num(row):return sum(int(w)*z[k]for k,w in row.items())
 def val(row):return F(num(row),m)
 # Restore exact finite charge coefficients. Sum only the unresolved tail contributions by Y.
 # Z_j and y are the interval auxiliary variables. The matrices are checked both on
 # the reported rational Z and on all choices of exact charges in their brackets.
 def Z(r,j):
  Y=F(z[s.k['gTail',r,min(j,dual[j])]],m)
  return tuple(Y+sum(G[i][n]*val(s.fine[r][i,j])for i in range(15))for n in range(2))
 assert all(num(s.P[r,i,j])==num(s.P[r,j,i]) for i,j,r in product(range(7),range(7),range(2)))
 yl,yh=map(sum,zip(*[Z(0,j) for j in idx]))
 assert yl<=F(z[s.y],m)<=yh
 assert (yl,yh)==tuple(map(sum,zip(*[Z(1,j) for j in idx])))
 assert yh-yl<F(1,10**9)
 S=10**15
 def quant(lo,hi):
  k=int(S*lo//1)
  assert k<=lo*S<=hi*S<=k+2
  return k
 Cc=FC.astype(object)
 def check(A,b,name):
  n=len(A)
  M=[[int(x)-int(i==j)*b*n for j,x in enumerate(v)]for i,v in enumerate(A)]
  result=pd(M)
  print(name,n,result)
  if strict:assert result
 for r in (0,1):
  p=s.parts[r,0][0];P=s.fine[r]
  A0=np.array([[quant(*(val(P[i,j])*c for c in inv(i,j)))for j in range(15)]for i in range(15)],dtype=object)
  H=(Cc.reshape(15,36).T@A0@Cc.reshape(15,36)).reshape(6,6,6,6).transpose(0,2,1,3).reshape(36,36)
  # Maximum tensor multiplicity sum is bounded by eight per slot or 64 per entry.
  assert FC.sum(axis=0).max()<=8
  check(H,128,'joint'+str(r))
  for mode in range(3):
   if mode==0 and r:continue
   w=[]
   for j in range(15):
    c,d=coeff(mode,j)
    a,b=Z(r,j)
    z0=val(s.budget[r][j])
    assert a<=z0<=b
    u=val(p[j])
    lo=c[0]*u+min(d[0]*a,d[0]*b)
    hi=c[1]*u+max(d[1]*a,d[1]*b)
    k=(lo*S)//1;w.append(k)
    # spectral safety for exact finite charge ranges 1e-10 wide
    assert k<=lo*S<=hi*S<k+10**6
    if mode and j:assert max(abs(lo),abs(hi))<=D[j]*v0
    if j==0:v0=lo
   check((np.array(w,dtype=object)@Cc.reshape(15,36)).reshape(6,6),8000000,'scalar'+str((r,mode)))
 check([[num(s.fine[1][i,dual[j]])for j in idx]for i in idx],0,'opp')
 check([[num(s.F6[1,i,bar[j]])for j in range(1,6)]for i in range(1,6)],0,'force')
 # Fierz words without outward rounding
 for r,eps,sg in product(range(2),(-1,1),(-1,1)):
  P0=lambda i,j:val(s.P[r,i,j])
  u=8*P0(0,0)-P0(5,0)/A[5][0]+eps*(2*P0(3,0)/A[3][int(eps>0)]-4*P0(1,0)/A[1][int(eps<0)])
  n=sg*(val(s.F6[r,1,2])-eps*val(s.F6[r,1,1]))
  assert u+n/A[1][int(n>0)]**2>0
 print('nine full matrix tests and all Fierz signs evaluated. Charge range',float(yl),float(yh))
 return yh
