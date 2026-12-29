from step19 import *
from corners import *
def control():
 s=core();add(s,read('newwing'));s.addplane(read('charges18c'))
 return s
def joint():
 s=control()
 flux(s)
 return s
