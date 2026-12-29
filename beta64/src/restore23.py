"""Equal conditional tail means, realised on two conjugate pairs of representations."""
import pair19 as pa
from fractions import Fraction as F
from math import gcd
from upper19 import lincheck,full
from restored21 import exact
def rebalance(s,z):
 q=z[s.k['gTail',]]
 m=sum(z[j]*v for j,v in s.parts[0,0][0][15].items())
 assert m>0
 y=[a*m for a in z];alter=set()
 for r in (0,1):
  for k in range(16):
   if k>pa.dual[k]:continue
   j=s.k['gTail',r,k];i=s.k['charge',r,k]
   a=sum(z[h]*v for h,v in s.fine[r][15,k].items())
   d=q*a-z[j]*m
   assert i not in alter and j not in alter
   alter.update((i,j))
   y[i]+=d;y[j]+=d
 g=gcd(*y)
 assert len(alter)==40 and s.y not in alter and s.one not in alter
 return [v//g for v in y],alter
def stats(s,z):
 bad=[];peak=F(0)
 for r in (0,1):
  def mass(i,j):return sum(z[k]*v for k,v in s.fine[r][i,j].items())
  for j in range(16):
   k=min(j,pa.dual[j])
   q=z[s.k['gTail',r,k]]
   v=F(5000000000*q,125000000000*mass(15,j)+mass(0,0))
   if v>1:bad.append((r,j))
   peak=max(peak,v)
 print('Unbalanced simple cap',len(bad),'peak',float(peak))
 return len(bad)
def trueLift(s,z):
 def num(d):return sum(z[j]*v for j,v in d.items())
 T=num(s.parts[0,0][0][15]);q=F(z[s.k['gTail',]],T)
 a=(2,3);b=(5,6)
 assert pa.ene(a)[1]<q<pa.ene(b)[0]
 assert all(pa.ene(i)==pa.ene(i[::-1]) and pa.alpha(i)==pa.alpha(i[::-1]) for i in (a,b))
 # Uniform lower bound on d_R alpha_R for each label used in the lift.
 A=[pa.alpha(i)[0]*pa.dim(*i)for i in [a,b]]
 low=min(A)
 assert low>F(1,500)
 N=[pa.A[j][0]*pa.D[j]for j in range(15)]+[F(1,500)]
 assert all(num(s.parts[0,0][0][i])<=N[i]*num(s.parts[0,0][0][0])for i in range(16))
 for r in (0,1):
  B=s.fine[r]
  assert num(B[0,0])>0
  for j in range(16):
   assert z[s.k['gTail',r,min(j,pa.dual[j])]]==q*num(B[15,j])
   for i in range(16):
    assert num(B[i,j])<=N[i]*N[j]*num(B[0,0]),(r,i,j)
 print('Common charge',float(q),'endpoints',float(pa.ene(a)[1]),float(pa.ene(b)[0]),'min absolute coefficient',float(low))
 return q
def repair(s,z,name,expected=None):
 if expected is not None:assert stats(s,z)==expected
 y,change=rebalance(s,z)
 lincheck(s,y,'balanced '+name)
 trueLift(s,y);full(s,y)
 val=exact(s,y,'balanced '+name)
 # No other column changed. Physical probabilities remain identical.
 assert val==exact(s,z,'original '+name)
 print('TAIL LIFT PASS',name)
 return y
