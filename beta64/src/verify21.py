"""No search or serialized model. Exact, directed certificates at beta 32/5."""
import sys
import ordered21,restored21
if not __debug__:raise SystemExit('Python assertions must be enabled')
from true21 import check_plans,reject
from harmonic21 import *
from joint21 import audit,extend
from classify20 import psd
from verify19 import point,prove
from upper19 import pd,lincheck
from allplane19 import restore
from checkprice20 import nodamage
from inspect21 import axial,trans
from copy import copy
from collections import defaultdict,Counter
def inherited(B,z):
 counts=Counter()
 for pos,M in enumerate(B):
  A=defaultdict(F)
  for (i,j,k),w in M.A.items():A[i,j]+=F(w)*z[k]
  assert psd(A,M.n),(pos,M.key)
  counts[M.key]+=1
 assert len(B)==sum(counts.values())==305
 print('Exact 305',counts,flush=True)
def positive(A,m):
 if len(A)<=7:return pd(A)
 # Numerical proposal. An integer residual certifies a positive definite matrix.
 assert A==[list(v)for v in zip(*A)] and all(type(v)is int for row in A for v in row)
 D=10**14
 X=np.array([[v/m for v in row] for row in A])
 for r in [1.e-12,1.e-14,1.e-16]:
  try:L=np.linalg.cholesky(X-r*np.eye(len(A)))
  except np.linalg.LinAlgError:continue
  L=np.array([[int(round(x*D))for x in row]for row in L],dtype=object)
  R=D**2*np.array(A,dtype=object)-m*(L@L.T)
  if all(2*row[i]>sum(abs(v)for v in row) for i,row in enumerate(R)):return True
 return pd(A)
def signedcheck(s,z):
 cnt=Counter()
 for i,M in enumerate(additional(s)):
  A=[[z[j]for j in r]for r in M.index.tolist()]
  assert positive(A,z[s.one]),(i,M.key)
  cnt[M.key,M.n]+=1
 print('Signed matrices',sum(cnt.values()),cnt,flush=True)
 assert sum(cnt.values())==2265
def put(s,B,tag,n):
 z=read(tag)
 impose_blocks(s,B,z['old'])
 impose_blocks(s,additional(s),z['law'])
 last(s,z)
 if 'h'in z:hcuts(s,z['h'])
 assert len(s.rows)==n,(tag,len(s.rows))
def first(s,B):
 z=read('witnessa')
 assert len(axial(s,z))==2 and sum(map(bool,trans(s,z)))==10
 a,b,c=axial(s,z)[bridge(0,0,0,3,3)][5]
 assert a-2*b+4*c<0 and F(b*b,4*a*c)>F('1.2173')
 m=copy(s);setup(m,'XYR')
 assert point(m,'requested','witnessa',True)<F('.449838126219')
 assert restore(z)==(21,3)
 assert restored21.exact(m,z,'witnessa')<F('.449838126216')
 inherited(B,z)
 m=copy(s);setup(m)
 lift=extend(m,z);audit(m,lift);ordered21.audit(m.k,lift,lift[m.one])
 print('REQUESTED INTERSECTION PASS',flush=True)
def whole(s,B,name,ceiling,plan):
 z=read(name)
 assert point(s,name,name,True)<F(ceiling)
 assert restore(z)==(21,3)
 assert restored21.exact(s,z,name)<F(ceiling)
 inherited(B,z);audit(s,z);ordered21.audit(s.k,z,z[s.one]);signedcheck(s,z)
 bad=check_plans(s,z,read(plan))
 if name=='all21':
  no,r=reject(s,z,read('outside21'))
  assert no==bad and len(no)==240 and r>F('6.60312')
  assert [sum(i<k for i in no)for k in (16,80,480)]==[12,49,240]
 else:assert not bad
def verify():
 print('Casimir checks',star19.validate(),flush=True)
 assert F('.58084388215303')<target[0]<=target[1]<F('.58084388215305')
 assert F('.52776954201451')<goal[0]<=goal[1]<F('.52776954201453')
 s=prior21()
 B=original(s)
 old=lincheck(s,read('control3'),'old linear program')
 assert old<F('.373105996093')
 y0,u0=prove(s,'j6')
 assert u0>F('.49916432249116') and y0<=old
 first(s,B)
 prep(s,B,'XYRJ')
 assert (len(s.k),len(s.eq),len(s.rows))==(41924,10570,34249)
 assert prove(s,'a0')[1]>F('.49917167504323')
 put(s,B,'c1',36063)
 assert prove(s,'b1')[1]>F('.49918572479509')
 whole(s,B,'all21','.443990739080','plans1')
 put(s,B,'c2',37844)
 assert prove(s,'b2')[1]>F('.49920053859129')
 z=read('all21')
 assert Counter(tag for tag,a in zip(s.tags,s.rows)if sum(v*z[j]for j,v in a.items())<0)==Counter({'conditional.R':24,'conditional.J':12})
 put(s,B,'c3',39641)
 y,u=prove(s,'b3')
 p=read('dualb3')
 nodamage(s,p,p[len(s.eq)])
 assert y>F('.37336903206115') and u>F('.49921842905170')
 assert y/target[1]>F('.64280444') and goal[1]-u<F('.028551112963')
 print('Control improvement',float(y-old),float((y-old)*delta[0]),'price increase',float(u-u0))
 assert (y-old)*delta[0]>F('.00003619')
 whole(s,B,'complete21','.443990510501','lateplans')
 from concrete21 import example,single
 from legprices21 import legprices
 for name,m in [('complete21',307),('all21',311)]:
  z=read(name);example(s,z);bad=single(s,z)
  assert len(bad)==546 and len({r for _,r,*q in bad})==m
  if name=='complete21':
   assert Counter(b[3]for b in bad)==Counter(J=519,R=16,seven=11)
   assert max(bad)[0]>F('453.21593')
 print('ALL SIGNED CHECKS PASS',flush=True)
 if '--core' in sys.argv:return
 legprices(s,read('turn4'))
 assert len(s.rows)==40501
 for name in ['complete21','all21']:
  z=read(name)
  failures=Counter(tag for tag,a in zip(s.tags[39641:],s.rows[39641:]) if sum(v*z[j]for j,v in a.items())<0)
  assert sum(failures.values())>0
  print('Additional leg prices violated by',name,failures)
 yraw,uraw=prove(s,'b4')
 assert yraw<y
 y1,u1=prove(s,'equal21')
 assert y1==F(37337619360876752162271,10**23) and u1>F('.49921941456949') and u1-u>F('.0000009855')
 assert y1/target[1]>F('.64281677') and goal[1]-u1<F('.028550127446')
 assert (y1-old)*delta[0]>F('.0000371825')
 nodamage(s,read('dualequal21'),37337619360876752162271)
 print('Further gain',float(y1-y),float(u1-u),'gap',float(goal[1]-u1))
 print('EXTENDED LEG PRICE PASS')
