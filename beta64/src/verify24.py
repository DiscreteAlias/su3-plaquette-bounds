"""Rebuild 56,200 prior rows and both later certificates. Python assertions required."""
import sys
if not __debug__:raise SystemExit('Run with assertions enabled')
import verify23 as old
from extend24 import *
from join23 import classify_join,problems
from together24 import classifyall,together
from axis24 import single,verifyaxis,paircount
from upper19 import lincheck
from compact23 import demo
from twocut24 import bothcheck
from decimal import Decimal as Dec,getcontext
getcontext().prec=46
def dec(a):return Dec(a.numerator)/Dec(a.denominator)
def price(s,tag):
 return pair_price(s,tag,read('dual'+tag))

def pair_price(s,tag,a):
 n=len(s.eq)
 assert len(a)==n+1+len(s.rows) and all(type(v)is int for v in a)
 assert s.onevec=={s.one:1} and min(a[n+1:])>=0
 q=[0]*len(s.k);entries=0
 for w,r in zip(a,s.eq+[s.onevec]+s.rows):
  m=max(map(abs,r.values()));assert type(m)is int and m>0
  for i,c in r.items():
   assert type(i)is int and 0<=i<len(q)and type(c)is int
   entries+=1
   if w:q[i]+=-((-w*c)//m)
 assert q[s.y]>0 and max(v for i,v in enumerate(q)if i not in (s.one,s.y))<=0
 b=a[n]-q[s.one];d=q[s.y]
 y=F(b,d);assert 0<y<1
 u=t[0]+delta[0]*y
 print('NEW PRICE',tag,b,d,'adjustment',-q[s.one],10**23-d,'entries',entries)
 print('y',dec(y),'u',dec(u),'share',dec(y/target[1]),'gap',dec(goal[1]-u))
 print('positive',sum(k>0 for k in a[n+1:]),'families',Counter(k for k,v in zip(s.tags,a[n+1:]) if v and k.startswith(('joint24.','axis24.','tied24.','vpair24.'))))
 return y
def changed(s,z,start):
 return Counter(k for k,r in zip(s.tags[start:],s.rows[start:]) if sum(c*z[j]for j,c in r.items())<0)
