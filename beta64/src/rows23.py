"""Reconstruct the finite lower searches in their priced order."""
import verify22
from mixed22 import *
from price23 import impose
from refined22 import imposequota
from share23 import applyshare
from gram23 import imposegram
def start(s,b):
 from terminal22 import lastrows
 from verify21 import put
 verify22.addround(s,b,'p22',42779)
 verify22.extra(s,b)
 lastrows(s,b,read('pointmatrix'))
def firstrows(s,b):
 rec=read('priceM23');assert len(rec)==802 and [i for i,p in rec[:768]]==list(range(768))
 impose(s,rec);assert len(s.rows)==50420
 verify22.addround(s,b,'s23',52185)
 mixedrows(s,read('rejects23'))
 assert len(s.rows)==52510
 imposequota(s,read('squota23'))
 assert len(s.rows)==52971
def secondrows(s,b):
 rec=read('sharecost23');assert len(rec)==70 and [i for i,p in rec[:64]]==list(range(64))
 applyshare(s,rec)
 gram=read('iocost23')
 assert len(gram)==356
 imposegram(s,gram)
 impose(s,read('priceT23'))
 imposequota(s,read('tquota23'))
 verify22.addround(s,b,'t23',56200)
