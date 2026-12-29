"""Restore all structural supports in the graph cache for the last lower search."""
from late19 import *
from audit19 import scan
def plus(s,spec):
 keys,e,R,_=load()
 selected=set(read('selection'))
 for j,(tag,r) in enumerate(R):
  if j not in selected:s.ge(tag,r)
 s.addplane(read('negupperfixed')+read('negwitnessmix'),False)
 s.addplane(spec['p'],False)
 expansion(s,[spec])
def get():
 s=state();expansion(s,read('late3'));return s
