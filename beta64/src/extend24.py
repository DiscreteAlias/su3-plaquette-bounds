from rows24 import *
from rows23 import *
from share23 import applyshare
from price23 import impose
from refined22 import imposequota
from axis24 import addaxis,addpairs
from together24 import addfull
def vrows(s,b):
 newrows(s)
 imposegram(s,read('iog24'))
 applyshare(s,read('cs24'))
 impose(s,read('mul24'))
 imposequota(s,read('quo24'))
 verify22.addround(s,b,'v24',59413)
def wrows(s,b,guess=None):
 addaxis(s,read('axcost24'))
 addpairs(s,read('axpair24'))
 addfull(s,read('twocost24'))
 jointrows(s,read('costw24'))
 imposegram(s,read('iogw24'))
 applyshare(s,read('csw24'))
 impose(s,read('mulw24'))
 imposequota(s,read('quow24'))
 if guess is None:
  from price22 import addround
  addround(s,b,'w24')
 else:verify22.addround(s,b,'w24',guess)
