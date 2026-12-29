from law21 import *
from blocks21 import translation
def axial(s,z):
 def val(e,c,k,l,r):return z[s.k[bridge(e,c,r,k,l)]]
 tests={}
 for e,c,k,l in product(H,repeat=4):
  v=tuple(val(e,c,k,l,t)for t in range(5))
  a=v[0];b=v[3];d=v[1]+v[2]+v[4]
  if b*b>4*a*d:
   tests[bridge(e,c,0,k,l)]=(F(b*b,4*a*d),e,c,k,l,(a,b,d))
 if tests:
  v=max(tests.values())
  print('axial2',len(tests),float(v[0]),v[1:5],[float(F(n,z[s.one]))for n in v[5]])
 return tests
def trans(s,z):
 n=len(s.eq);translation(s)
 v=[sum(z[j]*a for j,a in r.items())for r in s.eq[n:]]
 del s.eq[n:]
 print('D',sum(bool(i)for i in v),max(abs(i)for i in v)/z[s.one])
 return v
