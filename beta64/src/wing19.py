"""Reprice the four-channel supports and higher representations at 32/5."""
from star19 import *
from itertools import combinations
def upcharge():
 B6=B/6
 assert (F(25,2)-5*(1+B6))/B6**2>2*alpha(L[3])[1]
 assert alpha(L[1])[0]*15/B-1>alpha(L[5])[1]
 for j in range(1,5):
  for i in range(j+1):
   v=i,j-i
   for r in ([L[3],L[4]],[L[5]]):
    b=sum(alpha(z)[1] for z in r)
    assert sum(C[z]*m for a0 in r for z,m in fusion(v,a0).items())>b*(C[v]+tail)
def wing(s):
 upcharge()
 tl,th,r,R,m,M,n,N,eta,w,W,d,D=data()
 def channels(inp,rev,high,gap,name):
  for k,b in product([1,3],[F(0),F(3,2)]):
   g=floor(3*tl**5+k*tl**4*(6*m+8*n)+b*tl**4)
   s.ge(name,mix((1,rev),(k,high),(b,gap),(-g,inp)))
  for z in (F(1,3),):
   s.ge(name,mix((ceil((1+z)/(3*tl**3)),rev),(ceil((1+1/z)*(6/m+8/n)/(3600*tl**2)),high),(-floor((37*tl/30)**2),inp)))
 for k in range(4):
  for i0 in (3,5):
   f=floor(dim(*L[i0])**2*lam(L[i0])[0]**6)
   s.ge('higherLoop',{s.sq(i0,i0,i0,i0,k):1,s.sq(0,0,0,0,k):-f})
  for flip in [0,1]:
   def v(i,j):return vv(s.sq(j,i,1,1,k) if flip else s.sq(i,j,1,1,k))
   channels(vv(s.sq(0,1,0,0,k) if flip else s.sq(1,0,0,0,k)),v(2,1),mix((1,v(3,1)),(1,v(5,1))),v(0,1),'sfilter')
 H=[0,2,1,3]
 def parallel(f):
  for flip in [False,True]:
   def u(i,j,l):return vv(f(j,i,l) if flip else f(i,j,l))
   for a in (1,2):
    b=3-a
    channels(u(a,0,0),u(b,a,a),mix((1,u(3,a,a)),(1,u(3,b,b))),u(0,b,b),'filter')
 for g in product(range(4),repeat=4):
  if sum(g)!=3: continue
  def qq(x,y,h):
   gg=g[0],g[2],g[1],g[3]
   return s.k['near',min((x,y,h,g),(H[x],H[y],H[h],gg))]
  parallel(qq)
 for k,l in combinations_with_replacement(range(4),2):
  def qq(x,y,h):
   return s.k['bridge',min((x,y,h,k,l),(y,x,h,l,k),(H[x],H[y],H[h],k,l),(H[y],H[x],H[h],l,k))]
  parallel(qq)
 bins={}
 def bits(v):return sum(x<<i for i,x in enumerate(v))
 for (a,*v),j in s.k.items():
  if a!='wing':continue
  f,ww=v;vs=ext.wings(ww)
  for tt in vs:
   (co,l,r)=tt[0]
   if co!=l or l!=r:continue
   g,p,q=map(bits,zip(*tt[1:]))
   if g not in [0,1,2,3,5,7]:continue
   bins.setdefault((g,p,q,f,co),Counter())[j]+=F(1,len(vs))
 for g in (0,1,2,3,5,7):
  for v in [(j,)for j in range(8)]+[tuple(range(8))]+[tuple(i for i in range(8)if i>>j&1==r)for j,r in product(range(3),range(2))]:
   def get(f,co):return mix(*[(1,bins.get((g,p,q,f,co),{})) for p,q in product(v,v)])
   y=get(0,0);p=get(1,1);q=get(2,1)
   s.ge('wloop',mix((1,p),(-w,y)))
   s.ge('whigh',mix((1,q),(-floor(72*m**6+64*n**6),y)))
   channels(get(1,0),p,q,get(0,1),'wfilter')
