from branch25 import *
from math import sqrt
def simple(s,x,threshold=1.,tier=1):
 out=[]
 for i,d in enumerate(demands(s,tier)):
  tag,p,arr=d
  if len(arr)==1:continue
  m=[sqrt(float(W)*max(1.e-17,x[j]))for j,w,W in arr]
  tot=sum(m)
  if (tot*threshold)**2>float(9*t[0]**4)*x[p]:continue
  out.append([i,[max(1,round(1.e10*v/tot))for v in m]])
 return out
def lines(s,z):
 def val(tag,g,h,mode):
  def p(i,j,a):
   idx=s.k[key(tag,i,j,a,a,g,h)if mode=='mark' else key(tag,a,a,i,j,g,h)]
   return F(z[idx],z[s.one])
  r=p(0,1,0);m=p(1,2,1);n=p(1,3,1)
  return (r/(19*m+2*n),r,m,n,mode,tag,g,h)
 for tag,U in [('seven',K),('R',P),('J',G)]:
  for mode in ('leg','mark'):
   L=[val(tag,a,b,mode)for a,b in product(U,repeat=2)if mode=='mark'or a==b]
   a,r,m,n,_,_,g,h=max(L)
   print('19+2',tag,mode,g,h,'failed',sum(y[0]>1 for y in L),'ratio',float(a),'p,m,n',*[float(u) for u in (r,m,n)])
def rows2(s):
 cuts=read('priceb25')
 apply(s,cuts,1)
 print('Branch rows',len(cuts),len(s.rows),Counter(s.tags[66567:]),flush=True)
def check19():
 k=F('2.30681');theta=3*t[0]**2
 a,b=weights(6,0,1)[1,2][1],weights(6,0,1)[1,3][1]
 assert (theta+k)**2-(1+3*k/theta)**2*a/19-b/2>F('.16')
 assert F(383,100)*3*t[1]**2<k
