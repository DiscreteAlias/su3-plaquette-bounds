"""Rational output multiplier brackets for all 64 at the fixed first point."""
from share23 import *
def inflated(g,z,a,u):
 _,src,cap,_=g
 assert not set(src).intersection(cap)
 lifted=[u.denominator*x for x in z]
 for k in set(cap):lifted[k]=z[k]*u.numerator
 return checksplit(g,lifted,a)
def bracket(s,z):
 gr=list(splitgroups(s))
 A,B,price,allocation=read('scale23')
 assert (A,B)==(10806719056332,10806719056338)
 lo=F(A,10**13);hi=F(B,10**13)
 assert gr[32][0]==('J',0,0,0)
 row=combined(gr[32],price)
 q=sum(c*z[j]for j,c in row.items()if c>0)
 p=-sum(c*z[j]for j,c in row.items()if c<0)
 assert F(p,q)>lo
 L=read('sharebundle');bad={i for i,(mode,v)in enumerate(L)if mode=='reject'}
 assert len(allocation)==len(bad)
 for i,v in zip(sorted(bad),allocation):inflated(gr[i],z,v,hi if i==32 else F(107,100))
 print('Unique largest shared-cap inflation',float(lo),float(hi),gr[32][0],'others at most 1.07')
