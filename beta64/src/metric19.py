from tune19 import *
from corners import *
def terms(s):
 aff=mul(4,s.marg([1,2],[0],[1,2],[0]))
 off=mul(2,s.marg([1,2],[1,2],[0],[0]))
 return aff,off
def metric(s,params):
 gen=generator()
 v=lifts(s)
 aff,off=terms(s)
 for name in params:
  if not name.startswith('star:'):continue
  x,y,c,*_=map(F,name.split(':')[1:])
  stock=4*st.Q-st.s+st.sigma-st.fh
  r=gen(name)-(2*y*st.a+2*c*st.o+2*max(0,-y,-c)*stock)
  s.ge('FFmark',mix(*[(f,a)for f,a in zip(r,v)if f],(2*y,aff),(2*c,off)))
def baseline(s,dat):
 tl,th,r,R,m,M,n,N,eta,w,W,d,D=data()
 v=lifts(s)
 def lifted(row):
  return mix(*[(g,f)for g,f in zip(row,v)if g])
 p=lifted(st.p);z=v[8]
 for i in range(17,30):
  g=F(i,20)
  s.ge('circulate',mix((2,s.marg([1],[1],[1],[1])),(-w*(2*g-g**2),p),(-2*g*r*w,z)))
 V=floor((6*m+8*n)**2/(F(1,2)/m**4+1/n**4))
 s.ge('propagate',lifted(st.s-st.sigma-12*V*(st.U-st.h/128)))
 metric(s,[q for q,a in getrows()]+[t for k in dat for t in k['t']])
