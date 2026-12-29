"""Two-input reduction to a quadratic in the mixing coefficient."""
from join23 import *
def small(s,z,res,k,l,a=1):
 assert res in ('R','J') and a in (1,2)
 U=G if res=='J' else P
 pieces=[]
 for g,b in product(U,repeat=2):
  counts=(g[0],b[0])if res=='J' else (3-sum(g),3-sum(b))
  if counts!=(k,l):continue
  D=10**24
  def v(i,j,u,w):return z[s.k[key(res,i,j,u,w,g,b)]]
  def co(X):return min(X,3)
  def excess(i,j):
   p=v(0,0,i,j);d=-3*t[0]**2*p
   for (A,B),(u,W)in weights(6,i,j).items():
    if (A,B)==(a0,a0):continue
    x=p*v(1,1,co(A),co(B))*W
    d+=F(isqrt(x*D*D//1)+1,D)
   return d
  a0=3 if a==1 else 5
  u=excess(0,0);v1=excess(0,a);q=excess(a,a)
  assert u>0
  W=weights(6,a,a)[a0,a0][1]
  p=v(0,0,a,a)
  y=z[s.k[key('seven',1,1,a0,a0,k,l)]]
  den=W*p*y
  cost=max(0,min(v1,0)**2/u-q)**2/den
  pieces.append((cost,g,b,-v1/u,max(0,-q)**2/den,q,v1,u,den))
 return sorted(pieces,reverse=True)
def demo(s,z):
 terms=small(s,z,'J',2,2,1)
 m=z[s.one]
 y=z[s.k[key('seven',1,1,3,3,2,2)]]
 assert F('0.00005110187')<F(y,m)<F('0.00005110188')
 assert len(terms)==9 and sum(u[0]for u in terms)>F('1.49564855')
 assert sum(t0[0]>0 for t0 in terms)==8
 print('Unrestricted two-input lower ratio',float(sum(u[0]for u in terms)))
 x=(2,0,1,0);w=(2,1,0,0)
 lookup={(g,h):(q/m,v/m,d/m,den/(m*m)) for _,g,h,_,_,q,v,d,den in terms}
 # q is the ++ excess without the double sextet. v is the 0+ excess and d the 00 excess.
 a,b,c,D=lookup[x,x]
 assert a<F('0.00002847') and b<F('-0.00134552') and c<F('0.00443095') and D<F('1.69618e-7')
 e,_,_,T=lookup[w,x]
 assert lookup[w,x]==lookup[x,w]
 assert e<F('-0.00010376') and T<F('6.52468e-8')
 v=F(3,10)
 L=2*v*F('0.00134552')-v*v*F('0.00443095')-F('0.00002847')
 assert L>0
 M=L*L/F('1.69618e-7')
 N=F('0.00010376')**2/F('6.52468e-8')
 assert M>F('.85157')and N>F('.16500') and M+N>F('1.01658')and M+2*N>F('1.18159')
 print('Two-event ratios',float(M),float(N),float(M+N),float(M+2*N))
 print('TWO EVENTS PASS')
