"""Replay finite implications and feasible assignments. Assertions required."""
import sys
if not __debug__:raise SystemExit('Enable Python assertions.')
from rows23 import *
from upper19 import lincheck
from checkprice20 import nodamage
from verify19 import prove
from optimal23 import bracket, auditshare
from gram23 import verifyGram
from restore23 import repair
from bundle22 import checkbundles,count
from decimal import Decimal as DD,getcontext
getcontext().prec=42
def failed(s,z):
 return Counter(k for k,a in zip(s.tags,s.rows)if sum(v*z[j]for j,v in a.items())<0)
def check(s,b,tag,low,unbal,nb,ns,ng):
 z=verify22.common(s,b,'point'+tag,'plan'+tag,str(F(low,10**22)),str(F(low+1,10**22)))
 assert len(checkbundles(s,z))==nb and not count(s,z)
 bad,unk=classify22(s,z,read('pass'+tag));assert not bad and not unk
 bad,unk=auditshare(s,z,read('share'+tag));assert len(bad)==ns and not unk
 if ng is not None:
  bad,unk=verifyGram(s,z,read('io'+tag))
  assert len(bad)==ng and not unk
  if ng:assert set(i for _,i in bad)=={374,419,476}
 # All probability coordinates are unchanged by the repair.
 y=repair(s,z,tag,unbal)
 print('VERIFIED',tag,len(s.rows),'rows after tail correction')
 return z,y
