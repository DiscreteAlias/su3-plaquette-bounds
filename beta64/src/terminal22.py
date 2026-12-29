"""Check the additional supports and integer price for the resolved output test."""
from refined22 import *
from verify19 import prove
from checkprice20 import nodamage
import restored21
from upper19 import lincheck
def lastrows(s,b,z2):
 from verify22 import addround
 addround(s,b,'r22',48411)
 mixedrows(s,read('rejectr22'))
 assert len(s.rows)==48806
 lincheck(s,z2,'before resolved-output rows')
 assert restored21.exact(s,z2,'before resolved-output rows')<F('.443992270478')
 bills=read('quota')
 assert len(bills)==812 and [k for k,a in bills[:704]]==list(range(704))
 imposequota(s,bills)
 fail=Counter(t0 for t0,r in zip(s.tags[48806:],s.rows[48806:])if sum(c*z2[j]for j,c in r.items())<0)
 assert fail==Counter({'quota.J':60,'quota.R':16})
 print('Repeated support checks that reject second point',fail)
 assert len(s.rows)==49618
def refinedPrice(s,tag):
 g=10**23;e=len(s.eq);a=read('dual'+tag)
 assert len(a)==e+len(s.rows)+1 and all(type(v)is int for v in a)and min(a[e+1:])>=0
 assert s.onevec=={s.one:1}
 r=[0]*len(s.k)
 for v,row in zip(a,s.eq+[s.onevec]+s.rows):
  assert len(row)>0
  if not v:continue
  m=max(map(abs,row.values()))
  for j,w in row.items():
   assert type(w)is int and type(j)is int and 0<=j<len(r)
   r[j]+=(v*w+m-1)//m
 eY=max(0,r[s.y]-g)
 assert r[s.one]>=-g
 other=sum(s.limits[j]*max(0,c)for j,c in enumerate(r)if j not in (s.one,s.y))
 y=F(a[e]-r[s.one]-other,g+eY)
 assert 0<y<1
 print('Full price',tag,'normalization',a[e],'one excess',r[s.one],'other debit',other,'denominator',g+eY)
 print('Totals',sum(map(len,s.eq+s.rows))+1,'entries',sum(v>0 for v in a[e+1:]),'positive inequality prices',sum(t0.startswith('quota.')and c>0 for t0,c in zip(s.tags,a[e+1:])),'quota prices')
 print('Lower fractions',y.numerator,y.denominator,'y',float(y),'u',float(t[0]+delta[0]*y),'share',float(y/target[1]),'remaining',float(goal[1]-t[0]-delta[0]*y))
 return y
def endprice(s,b,z,z2):
 lastrows(s,b,z2)
 y0,_=prove(s,'r22')
 y=max(y0,refinedPrice(s,'r22'))
 assert y==F(37374722371479142477929,10**23)
 a=read('dualr22')
 assert a[len(s.eq)]==37374722371471728967680
 a[len(s.eq)]+=7413510249
 nodamage(s,a,37374722371479142477929)
 floor=t[0]+delta[0]*y
 assert floor>F('.4992704729144686')
 assert y/target[1]>F('.6434555569896') and goal[1]-floor<F('.02849906910006')
 assert delta[0]*(y-F(37337619360876752162271,10**23))>F('.00005105834497')
 from united22 import united
 united(s,b,z,z2)
 print('FULL PRICE PASS')
