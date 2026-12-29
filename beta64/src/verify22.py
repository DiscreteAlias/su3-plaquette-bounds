"""Check both sets of 480 groups and the extension to signed matrix amplitudes."""
import sys
if not __debug__:raise SystemExit('Python assertions must be enabled')
import verify21 as v
from mixed22 import *
from private22 import verifyrelax
from cross22 import gap
from legprices21 import legprices
from checkprice20 import nodamage
from verify19 import prove
def rebuild22():
 s=prior21();b=original(s)
 prep(s,b,'XYRJ')
 for k,n in [('c1',36063),('c2',37844),('c3',39641)]:v.put(s,b,k,n)
 legprices(s,read('turn4'))
 assert (len(s.k),len(s.eq),len(s.rows))==(41924,10570,40501)
 return s,b
def addround(s,b,tag,n):
 d=read('delta'+tag);impose_blocks(s,b,d['old']);impose_blocks(s,additional(s),d['law']);last(s,d)
 if tag=='p22':assert sorted(k for k,c in d['g'])==list(range(960))
 addprices(s,d['g'])
 assert len(s.rows)==n
 print('Added round',tag,n,len(d['g']),flush=True)
def old(s):
 from turnover21 import single
 failed=None
 for name,tag,ng in [('complete21','old22',307),('all21','other22',311)]:
  z=read(name);bad=single(s,z)
  assert len(bad)==546 and len(set(k for _,k,*_ in bad))==ng
  groups,rat=exactplans(s,z,read(tag+'plans'),480,read(tag+'ex'))
  assert len(groups)==323 and {480+k for _,k,*_ in bad}<=groups
  if failed is None:failed=groups
  else:assert groups==failed
 print('OLD GROUP CLASSIFICATION PASS')
def common(s,b,name,plan,lo,hi):
 z=read(name);ceiling=F('.46')if name=='point960' else F('.58')
 assert v.point(s,name,name,True)<ceiling
 assert v.restore(z)==(21,3)
 y=v.restored21.exact(s,z,name)
 assert F(lo)<y<F(hi)
 v.inherited(b,z);v.audit(s,z);v.ordered21.audit(s.k,z,z[s.one]);v.signedcheck(s,z)
 _,rat=exactplans(s,z,read(plan))
 assert max(rat)<1
 return z
def checknew(s,b):
 a0,u0=prove(s,'equal21')
 nodamage(s,read('dualequal21'),37337619360876752162271)
 old(s)
 addround(s,b,'p22',42779)
 y,u=prove(s,'p22')
 nodamage(s,read('dualp22'),37349059661453473087488)
 assert y>F('.37349059661453') and u>F('.49923515784218')
 z=common(s,b,'point960','plan960','.4439482289880297066138','.4439482289880297066139')
 print('ALL 960 GROUPS PASS',flush=True)
 data=read('mix960')
 bad,u0s=classify22(s,z,data)
 assert len(bad)==281 and not u0s
 assert Counter(listtag for i,(listtag,*_)in enumerate(mixed(s))if i in bad)==Counter(seven=8,R=17,J=256)
 prv,un=verifyrelax(s,z,read('exclusive22'),bad)
 assert len(prv)==204 and not un
 r=gap(s,z,list(mixed(s))[14],1,2,1)
 print('Count pair (3,2), signs together, lower ratio',float(r))
 assert r>F('1.74172185')
 print('MIXED CLASSIFICATION PASS',flush=True)
 return z
def extra(s,b):
 addround(s,b,'q22',44995)
 rec=read('rejectq22')
 assert all([i,h]in rec for i,(name,h)in enumerate(read('mix960')) if name=='reject')
 mixedrows(s,rec)
 assert len(s.rows)==45688
 print('Extended',len(s.rows),'matrix supports',len(rec))
def run():
 print('Casimir margins',star19.validate())
 s,b=rebuild22()
 z=checknew(s,b)
 if '--core' in sys.argv:return
 extra(s,b)
 from final22 import finish
 finish(s,b,z)
 from beyond22 import beyond
 z2=beyond(s,b,z)
 if '--matrix' in sys.argv:return
 from terminal22 import endprice
 endprice(s,b,z,z2)
