"""Rational finite programs at beta = 32/5. Rows >= 0."""
from graph19 import *
from coef19 import *
from math import gcd,isqrt,lcm
from itertools import product,combinations_with_replacement
from mixed import step,fusion
import proved,sd18
L=ext.L
bar=ext.bar
C,tail,scale=sums()
c,t,tp,target,goal=parameters()
delta=(tp[0]/t[1],tp[1]/t[0])
def floor(a,g=10**10):return F((g*a)//1,g)
def ceil(a,g=10**10):return -floor(-a,g)
@lru_cache(None)
def alpha(x):
 if x==(0,0):return F(1),F(1)
 return C[x]/(C[0,0]+tail),(C[x]+tail)/C[0,0]
@lru_cache(None)
def lam(x):return tuple(a/dim(*x)for a in alpha(x))
def charge(x):
 if x==(0,0):return F(0)
 if sum(x)==1:return F(1)
 return floor((sum(C[y] for y in shifts(*x))/(6*(C[x]+tail))-t[1])/delta[1])
E=[charge(i) for i in L[:6]]+[min([charge((m,j-m))for j in range(3,6)for m in range(j+1)]+[floor((F(6)/B-t[1])/delta[1])])]
def test_scalar():
 assert E[-1]>3 and min(E[3:])>F(19,10)
 a=alpha((1,0))[1];lam0=B/6
 for j in range(1,5):
  for i in range(j+1):
   v=i,j-i
   assert sum(C[z]for z in step(v,True))>a*(C[v]+tail)
 assert (2-lam0*a)*5*lam0/2>lam0*a and (3-lam0*a)*4*lam0/6>lam0*a-1
@lru_cache(None)
def spread(i):
 r=L[i]
 return [(v,ceil(F(dim(*v),3*dim(*r))*lam(r)[1]/lam(v)[0]))for v in step(r,False)]
def coarse(v,k=6):
 return min(k,L.index(v)) if v in L else k
def mix(*pairs):
 d=Counter()
 for f,r in pairs:
  for j,v in r.items():d[j]+=f*v
 return {j:v for j,v in d.items() if v}
def norm(d):
 m=lcm(*(v.denominator for v in d.values()))
 vals={j:v.numerator*(m//v.denominator) for j,v in d.items()if v}
 g=gcd(*vals.values())
 return {j:i//g for j,i in vals.items()}
def vv(i):return {i:1}
class State:
 def __init__(self):
  self.k,self.eq,R,self.total=load()
  self.rows=[d for g,d in R]; self.tags=[g for g,d in R]
  self.families={};self.y=self.k['y',]
  self.one=self.k['old','one'];self.obj={self.y:1};self.onevec=vv(self.one)
  self.singles=[self.marg([i]) for i in range(7)]
  self.energy=mix(*[(v,r)for v,r in zip(E,self.singles)])
  self.ge('energy',mix((1,self.obj),(-1,self.energy)))
  self.limits=[1]*len(self.k)
  proved.setkeys(self.k)
  self.ang={(i,j):self.marg([i],b=[bar[j]])for i,j in product(range(7),repeat=2)}
  self.opp={(i,j):self.marg([i],[j])for i,j in product(range(7),repeat=2)}
 def var(self,key,cap=1):
  assert key not in self.k
  j=len(self.k);self.k[key]=j
  self.limits.append(cap)
  return j
 def ge(self,name,row):
  if row:self.tags.append(name);self.rows.append(norm(row))
 def equal(self,row):
  if row:self.eq.append(norm(row))
 def sq(self,e,c,a,b,k):return self.k[(*ext.flips(e,c,a,b),k)]
 def marg(self,u=range(7),v=range(7),a=range(7),b=range(7),k=range(4)):
  return dict(Counter(self.sq(*x)for x in product(u,v,a,b,k)))
 def build(self):
  test_scalar()
  z=range(7)
  for e,c0,k in product(z,z,range(4)):
   if (e,c0)>(bar[e],bar[c0]):continue
   self.families['leg',e,c0,k]=[[self.sq(e,c0,a,b,k) for a in z]for b in z]
  self.alloc()
 def alloc(self):
  self.groups=[]
  for k in range(4):
   self.groups.append(([((i,j),self.sq(i,j,0,0,k)) for i,j in product(range(6),repeat=2)], {(a,b):self.sq(a,b,1,1,k) for a,b in product(range(7),repeat=2)},6))
   self.groups.append(([((i,i),self.sq(0,0,i,i,k)) for i in range(6)],{(a,b):self.sq(1,1,a,b,k) for a,b in product(range(7),repeat=2)},6))
  H=[0,2,1,3]
  for g in product(range(4),repeat=4):
   if sum(g)!=3:continue
   def qq(x,y,h):
    gg=g[0],g[2],g[1],g[3]
    return self.k['near',min((x,y,h,g),(H[x],H[y],H[h],gg))]
   self.groups.append(([((i,j),qq(i,j,0))for i,j in product(range(3),repeat=2)],{(x,y):qq(x,y,1)for x,y in product(range(4),repeat=2)},3))
  for k,l in combinations_with_replacement(range(4),2):
   def qq(x,y,h):
    return self.k['bridge',min((x,y,h,k,l),(y,x,h,l,k),(H[x],H[y],H[h],k,l),(H[y],H[x],H[h],l,k))]
   self.groups.append(([((i,j),qq(i,j,0))for i,j in product(range(3),repeat=2)],{(x,y):qq(x,y,1)for x,y in product(range(4),repeat=2)},3))
  self.cones=[]
  for group,(sources,outputs,k0) in enumerate(self.groups):
   buckets={}
   for (i,j),r in sources:
    out=Counter()
    for (a,p),(b,q) in product(spread(i),spread(j)):
     out[coarse(a,k0),coarse(b,k0)]+=ceil(p*q)
    A=[]
    for t0,v in out.items():
     h=self.var(('used',group,i,j,*t0))
     A.append((h,v));buckets.setdefault(t0,[]).append(h)
    self.cones.append((r,A))
    self.ge('newalloc',mix((-floor(9*t[0]**4),vv(r)),*[(v*len(A),vv(h))for h,v in A]))
   for t0,ids in buckets.items():self.ge('capacity',{outputs[t0]:1,**{h:-1 for h in ids}})
 def addplane(self,rows,sd=True):
  for t0,q in rows:self.ge('mixed',proved.exactrow(t0,q))
  if sd:
   for z in sd18.sdrows(sd18.sdspec()):self.ge('staples',z)
