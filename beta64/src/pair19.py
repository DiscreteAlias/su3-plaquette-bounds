"""Finite pair hybrid. Exact reinsertion through the degree-four character table.
For a pooled charge a single nonnegative entry is used across all equations.
"""
from corners import *
from itertools import combinations_with_replacement
import numpy as np
R=L[:6]+[(i,d-i) for d in (3,4) for i in range(d+1)]
dual=[R.index(v[::-1]) for v in R]+[15]
idx=range(16)
bins=[[i]for i in range(6)]+[list(range(6,16))]
# Full set of reciprocal coefficients for contractions.
A=[alpha(x)for x in R]
D=[dim(*x) for x in R]
def ene(v):
 l=charge(v)
 if sum(v)<=1:return (l,l)
 return (l,ceil(((sum(C[y]for y in shifts(*v))+6*tail)/(6*C[v])-t[0])/delta[0]))
G=[ene(v)for v in R]
gmin=min([charge((i,d-i)) for d in range(5,10)for i in range(d+1)]+[floor((10/B-t[1])/delta[1])])
assert gmin>4 and G[1]==(1,1)
def add_bounds(s,j,d0,d1,tag):
 s.ge(tag,sub(vv(j),d0));s.ge(tag,sub(d1,vv(j)))
def uni(s,k,l,h):
 q=s.var(k)
 add_bounds(s,q,l,h,'reinsert')
 return vv(q)
def moment(s,z,coef):
 s.ge('absolute',mix((ceil(coef),z[0]),(-1,z[1])))
def contractions():
 F0=np.zeros((15,6,6),dtype=np.int64)
 for a,b in product(range(6),repeat=2):
  for v,n in fusion(R[a],R[dual[b]]).items():F0[R.index(v),a,b]=n
 assert np.all(F0[:6,:3,:3]==proved.tensor('T')[:6])
 return F0
FC=contractions()
@lru_cache(None)
def inv(i,j):
 return 1/(A[i][1]*A[j][1]),1/(A[i][0]*A[j][0])
def table(s):
 # Include all four formal substitutions (delete/restore either face).
 s.fine={};s.budget={};s.parts={}
 p={}
 for i in idx:
  a=min(i,dual[i])
  if i<6:p[i]=s.singles[i]
  elif a<i:p[i]=p[a]
  else:p[i]=vv(s.var(('single',i)))
 s.equal(sub(s.singles[6],mix(*[(1,p[i])for i in bins[6]])))
 # Choose one physical higher charge, extend to both geometries.
 g=vv(s.var(('gTail',)))
 for n in range(2):
  diff=mix((1,s.obj),(-1,g),*[(-G[i][n],p[i])for i in range(15)])
  s.ge('exactEnergy',mul(1-2*n,diff))
 s.ge('exactEnergy',sub(g,mul(gmin,p[15])))
 for r in (0,1):
  P={};Y={}
  for i,j in product(idx,repeat=2):
   a,b=fold(i,j,dual)
   if (i,j)!=(a,b):P[i,j]=P[a,b];continue
   if max(a,b)<6:P[i,j]=s.P[r,a,b]
   else:P[i,j]=vv(s.var(('pair',r,a,b)))
   if b<15 and a<15:moment(s,(P[0,0],P[i,j]),A[i][1]*A[j][1]*D[i]*D[j])
  for i,j in product(range(7),repeat=2):
   if 6 not in (i,j) or fold(i,j)!=(i,j):continue
   s.equal(sub(s.P[r,i,j],mix(*[(1,P[a,b]) for a,b in product(bins[i],bins[j])])))
  for i in idx:
   if i>=6 and i<=dual[i]:s.equal(sub(p[i],mix(*[(1,P[i,j])for j in idx])))
   if i>dual[i]:Y[i]=Y[dual[i]]
   else:
    Y[i]=vv(s.var(('gTail',r,i)))
    s.ge('cell-energy',sub(Y[i],mul(gmin,P[15,i])))
  s.equal(sub(g,mix(*[(1,Y[j])for j in idx])))
  # U_j = E[q_j(V) h(U)] - t p_j = delta * E_j. E_j is in [0,y].
  Z={}
  for j in idx:
   if j>dual[j]:Z[j]=Z[dual[j]];continue
   def value(n):return mix((1,Y[j]),*[(G[i][n],P[i,j])for i in range(15)])
   Z[j]=uni(s,('charge',r,j),value(0),value(1))
  s.equal(sub(s.obj,mix(*[(1,Z[j])for j in idx])))
  s.budget[r]=Z
  s.fine[r]=P
  # normalized moment tables divided by the relevant alpha at evaluation
  s.parts[r,0]=(p,{})
  # V alone deleted, with weights h_U+1/2 and 1-h_U.
  s.parts[r,1]=(p,Z)
  s.parts[r,2]=(p,Z)
  # All label characters bounded in magnitude. For + and - either sign allowed.
  for mode in [1,2]:
   for j in range(1,15):
    if j>dual[j]:continue
    for sign in (1,-1):linear(s,r,mode,{0:D[j],j:sign},'reinsert-norm')
def coeff(mode,j):
 a,b=A[j]
 if mode==0:return ((1/b,1/a),(0,0))
 if mode==1:return (((t[0]+F(1,2))/b,(t[1]+F(1,2))/a),(delta[0]/b,delta[1]/a))
 assert mode==2
 return (((1-t[1])/b,(1-t[0])/a),(-delta[1]/a,-delta[0]/b))
coeff=lru_cache(None)(coeff)
def linear(s,r,mode,weights,tag='physical-Gram'):
 p,Z=s.parts[r,mode];ls=[]
 for j,h in weights.items():
  if not h:continue
  c,d=coeff(mode,j);ls.append((ceil(h*c[int(h>0)]),p[j]))
  if mode:ls.append((ceil(h*d[int(h>0)]),Z[j]))
 s.ge(tag,mix(*ls))
def support(s,Q):
 for r,mode,vec in Q:
  assert all(type(z)==int and abs(z)<=10**6 for z in vec) and r in (0,1)
  if mode==3:
   # whole 36 by 36 joint character Gram
   v=np.asarray(vec,dtype=np.int64).reshape(6,6)
   # H[i,j] = sum_{a,b,c,d} v_ab v_cd C_iac C_jbd
   h=((v.T@FC@v).reshape(15,36)@FC.reshape(15,36).T)
   s.ge('joint-Gram',mix(*[(ceil(int(h[i,j])*inv(i,j)[int(h[i,j]>0)]),s.fine[r][i,j]) for i,j in product(range(15),repeat=2)if h[i,j]]))
  elif mode==4:
   # full 16 by 16 opposite label Gram
   assert r and len(vec)==16
   s.ge('label-RP',mix(*[(vec[i]*vec[j],s.fine[1][i,dual[j]])for i,j in product(idx,repeat=2)]))
  elif mode==5:
   assert r and len(vec)==5
   s.ge('flux-matrix',mix(*[(vec[i-1]*vec[j-1],s.F6[1,i,bar[j]]) for i,j in product(range(1,6),repeat=2)]))
  else:
   assert mode in [0,1,2] and len(vec)==6
   v=np.array(vec,dtype=np.int64)
   linear(s,r,mode,dict(enumerate(map(int,v@FC@v))))
def blocks(s,x):
 for r in (0,1):
  for mode in range(3):
   if r and not mode:continue
   p,Z=s.parts[r,mode]
   w=[float(coeff(mode,j)[0][0])*dot(p[j],x)+(float(coeff(mode,j)[1][0])*dot(Z[j],x) if mode else 0)for j in range(15)]
   yield r,mode,np.einsum('i,iac->ac',w,FC)
  P=s.fine[r]
  vals=np.array([[float(inv(i,j)[0])*dot(P[i,j],x) for j in range(15)] for i in range(15)])
  yield r,3,np.einsum('ij,iac,jbd->abcd',vals,FC,FC,optimize=True).reshape(36,36)
 yield 1,4,np.array([[dot(s.fine[1][i,dual[j]],x) for j in idx]for i in idx])
 yield 1,5,np.array([[dot(s.F6[1,i,bar[j]],x) for j in range(1,6)]for i in range(1,6)])
def cut(s,x,verbose=True,tol=2e-10):
 out=[]
 for r,k,M in blocks(s,x):
  assert np.max(abs(M-M.T))<1e-7
  a,v=np.linalg.eigh(M)
  if verbose:print('eig',r,k,len(a),round(float(a[0]),11),sum(a<-tol))
  for i,y in enumerate(a):
   if y>=-tol:break
   out.append([r,k,[int(round(h*10**6))for h in v[:,i]]])
 return out
def seed(s):
 rows=[]
 for mode,n in ((4,16),(5,5)):
  for i,j in combinations(range(n),2):
   for a in [1,-1]:
    g=[0]*n;g[i]=1;g[j]=a;rows.append((1,mode,g))
  for i in range(n):
   g=[0]*n;g[i]=1;rows.append((1,mode,g))
 support(s,rows)
