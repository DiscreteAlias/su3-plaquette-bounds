"""Reprice selected incidence and four-channel tests at beta 32/5."""
from newbase import *
import sys
sys.path.insert(0,str(GRAPH/'star'))
import rows as st
def cas(r):
 i,j=r
 return F(i*i+i*j+j*j+3*i+3*j,3)
@lru_cache(None)
def data():
 (tl,th),(ml,mh),(nl,nh)=[(floor(lam(L[i])[0]),ceil(lam(L[i])[1]))for i in (1,3,5)]
 assert 0<ml<=mh<tl and 0<nl<=nh<tl
 dl,dh=floor(delta[0]),ceil(delta[1])
 return tl,th,floor(dl/th),ceil(dh/tl),ml,mh,nl,nh,min(E[3:])-1,floor(18*tl**6),ceil(18*th**6),dl,dh
@lru_cache(None)
def validate():
 tl,th,r,R,m,M,n,N,eta,w,W,d,D=data()
 A,h,z=sums(B,100)
 bound=F(2*50*49,51)/B
 assert bound/20>F(37,30)*th
 assert th*bound/6>F(17,18)*th**2
 for k,b in product([1,3],[0,F(3,2)]):assert min(tl,k*m,k*n)*bound>th/3*(b+3*th+k*(6*M+8*N))
 lo1=lo2=F(1)
 for d0 in range(1,50):
  for i in range(d0+1):
   v=i,d0-i
   p0,p1=[sum(A[u]for u in step(v,g))/(A[v]+h)for g in (False,True)]
   for y in step(v,True):
    low=F(dim(*v),dim(*y))*A[y]/(A[v]+h)
    high=F(dim(*v),dim(*y))*(A[y]+h)/A[v]
    H=6*(cas(y)-cas(v)-F(4,3))/B
    u1=low/3; u3=(2*p0+p1-3*high-3*H)/6
    u6=(4*p0- (sum(A[u]for u in step(v,True))+3*h)/A[v]+3*low+3*H)/6
    u8=p1-high/3
    lo1=min(lo1,u3+(u6+u8)/20-F(37,30)*th)
    assert (p0+p1)/6-high/18>F(17,18)*th
    for k,b in product((1,3),(0,F(3,2))):
     lo2=min(lo2,b*u1+tl*max(0,u3)+k*(m*max(0,u6)+n*max(0,u8))-th/3*(b+3*th+k*(6*M+8*N)))
 assert lo1>0 and lo2>0,(float(lo1),float(lo2))
 return float(lo1),float(lo2)
@lru_cache(None)
def generator():
 from algebra19 import system
 gen,_,_=system(B,B,False)
 return gen
@lru_cache(None)
def getrows():
 gen=generator()
 names={'hi','circ','coh','split:1','split:3','split:5','rate:1/3'}
 for f in [GRAPH/'star'/'anchors.txt',GRAPH/'extra.txt']:
  for a in f.read_text().split():
   if a.split(':')[0] in ('star','split','plane','reject','bulk','wing','rot','filter','adj','rate','site'):names.add(a)
 return [(i,gen(i))for i in sorted(names)]
def apply(s):
 # lift into the same square and eight-way vacancy counts
 v=[vv(s.k['old',i])for i in st.names[:13]]
 bins=[t for t in s.k if t[0]=='cnt']
 v+=[{s.k[y]:1 for y in bins if y[1][:6]+(y[1][6]+y[1][7],)==g} for g in st.grid]
 s.ge('zCap',mix(*[(f,a)for f,a in zip(st.p,v)if f],(-1,v[8])))
 for name,row in getrows():
  assert len(row)==len(v)
  s.ge('refit-'+name.split(':')[0],mix(*[(f,a)for f,a in zip(row,v)if f]))
 # Four-channel inequality, conditional on the number of other vacant opposites.
 tl,th,r,R,m,M,n,N,eta,w,W,d,D=data()
 for k in range(4):
  src=s.marg([1,2],[0],[0],[0],[k])
  for l,b in product([1,3],[0,F(3,2)]):
   g=floor(3*tl**5+l*tl**4*(6*m+8*n)+b*tl**4)
   s.ge('condition',mix((2,s.marg([2],[1],[1],[1],[k])),(2*l,s.marg([3,5],[1],[1],[1],[k])),(2*b,s.marg([0],[1],[1],[1],[k])),(-g,src)))
